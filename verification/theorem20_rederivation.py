"""Phase 5: Theorem 20 constants estimated WITHOUT using the claimed values 2/3, 1, 1, 3.
(i) Brute-force continuum oracle: lattice theta+Z, objectives h1, h2, hinf evaluated directly at the lattice points
    within distance 3 of each real minimiser (all lattice minimisers of a convex function with unique real minimiser t
    lie within distance 1 of t); no selection rules, no closed forms.
(ii) The scaled agreement probabilities sqrt(rho)G12, rho G1inf, rho G12inf, rho G2inf are integrated numerically
    over the scaled variable on generous ranges (x <= 3, y <= 8, z <= 16; outside these ranges the integrand vanishes
    by Theorem 12, which is proved independently of Theorem 20), for rho = 1e2 ... 1e6, and Richardson-extrapolated
    assuming an error term c * rho^(-1/2).
(iii) Separately, the limit profiles derived in the proof are integrated exactly (Fractions).
Output: data/raw/theorem20_rederivation.json.  Numerical evidence only.
A first run in double precision gave spurious values for rho_G2inf at rho >= 1e5 (h2 ~ 1e11 exceeds the
resolution of the tie tolerance); this version uses numpy long double (80-bit) throughout."""
import json, os
import numpy as np
from fractions import Fraction as F
NT = 3000
TH = ((np.arange(NT) + 0.5) / NT).astype(np.longdouble)   # long double: values reach ~1e12 at rho = 1e6

def agree(r, rho):
    r, rho = np.longdouble(r), np.longdouble(rho)
    t = {"1": 0.0, "2": r * r * rho / (1 + r * r), "i": r * rho / (1 + r)}
    h = {"1": lambda x: np.abs(x) + r * np.abs(x - rho), "2": lambda x: x * x + r * r * (x - rho) ** 2,
         "i": lambda x: np.maximum(np.abs(x), r * np.abs(x - rho))}
    K = {}
    for k in "12i":
        base = np.floor(t[k] - TH) + TH                   # lattice point <= t
        pts = base[:, None] + np.arange(-3, 4)[None, :]
        v = h[k](pts)
        m = v.min(axis=1, keepdims=True)
        K[k] = {i: set() for i in range(0)}
        K[k] = np.round(np.where(v <= m + np.longdouble(1e-15) * np.maximum(1, np.abs(m)), pts, np.nan), 9)
    def inter(A, B):
        return np.array([bool(set(A[i][~np.isnan(A[i])]) & set(B[i][~np.isnan(B[i])])) for i in range(NT)])
    a12, a1i, a2i = inter(K["1"], K["2"]), inter(K["1"], K["i"]), inter(K["2"], K["i"])
    return a12.mean(), a1i.mean(), a2i.mean(), (a12 & a1i).mean()

def scaled(rho, n=240):
    xs = (np.arange(n) + 0.5) / n * 3.0
    G12 = np.mean([agree(x / np.sqrt(rho), rho)[0] for x in xs]) * 3.0
    ys = (np.arange(n) + 0.5) / n * 8.0
    low = [agree(y / rho, rho) for y in ys]
    G1i = np.mean([v[1] for v in low]) * 8.0; Gall = np.mean([v[3] for v in low]) * 8.0; G2i_low = np.mean([v[2] for v in low]) * 8.0
    zs = (np.arange(n) + 0.5) / n * 16.0
    G2i_high = np.mean([agree(1 - z / rho, rho)[2] for z in zs]) * 16.0
    return {"sqrt_rho_G12": G12, "rho_G1inf": G1i, "rho_Gall": Gall, "rho_G2inf": G2i_low + G2i_high}

res = {"raw": {}, "richardson": {}}
rhos = [1e2, 1e3, 1e4, 1e5, 1e6]
for rho in rhos:
    res["raw"][f"{rho:.0e}"] = scaled(rho)
    print(rho, res["raw"][f"{rho:.0e}"], flush=True)
for key in ["sqrt_rho_G12", "rho_G1inf", "rho_Gall", "rho_G2inf"]:
    v = [res["raw"][f"{r:.0e}"][key] for r in rhos]
    # Richardson with error ~ c rho^{-1/2}: L = (s2 V2 - s1 V1)/(s2 - s1), s = sqrt(rho)
    s = [np.sqrt(r) for r in rhos]
    res["richardson"][key] = [(s[i + 1] * v[i + 1] - s[i] * v[i]) / (s[i + 1] - s[i]) for i in range(len(v) - 1)]
# (iii) exact integrals of the limit profiles derived in the proof
res["exact_profile_integrals"] = {
    "int_0^1 (1-x^2) dx": str(F(1) - F(1, 3)),
    "int_0^{1/2} 1 dy + int_{1/2}^{3/2} (3/2-y) dy": str(F(1, 2) + (F(3, 2) * 1 - (F(9, 8) - F(1, 8)))),
    "int_0^4 (1 - z/4) dz": str(F(4) - F(16, 8)),
}
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "raw", "theorem20_rederivation.json"), "w"), indent=1, default=float)
print(json.dumps(res["richardson"], indent=1, default=float)); print(res["exact_profile_integrals"])
