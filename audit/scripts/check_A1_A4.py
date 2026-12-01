"""Phase 5: exact checks for external-audit items A1 (l_inf real minimiser argument) and A4 (Lemma 23 incl. ties).
Pure Fraction arithmetic; brute force over lattice points.  Output: data/raw/A1_A4_checks.json"""
import json, os, itertools
from fractions import Fraction as F
from math import floor

h1 = lambda t, r, rho: abs(t) + r * abs(t - rho)
hi = lambda t, r, rho: max(abs(t), r * abs(t - rho))
out = {}
# ---------------- A1: the claim "for tau < t_inf the second term dominates" is false; the correct argument holds
r, rho, tau = F(1, 2), F(1), F(-10)
out["A1_counterexample"] = {"r": "1/2", "rho": "1", "tau": "-10", "|tau|": str(abs(tau)), "r|tau-rho|": str(r * abs(tau - rho)),
                            "second_term_dominates": r * abs(tau - rho) >= abs(tau)}
# correct argument: for tau < t_inf, h >= r(rho - tau) > r(rho - t_inf) = h(t_inf); for tau > t_inf, h >= tau > t_inf = h(t_inf)
bad = 0; n = 0
for rn in range(1, 12):
    for rd in range(rn + 1, 13):
        r = F(rn, rd)
        for rho in [F(k, 4) for k in range(1, 41)]:
            ti = r * rho / (1 + r)
            for tau in [ti + F(j, 7) for j in range(-120, 121) if j]:
                n += 1
                if not hi(tau, r, rho) > hi(ti, r, rho):
                    bad += 1
out["A1_unique_minimiser_check"] = {"cases": n, "failures": bad}
# ---------------- A4: Lemma 23 (a) and (b), exact, including constructed ties
def lattice_min(f, theta, r, rho):
    pts = [theta + k for k in range(-4, int(rho) + 6)]
    vals = {p: f(p, r, rho) for p in pts}
    m = min(vals.values())
    return {p for p, v in vals.items() if v == m}

a_cases = a_bad = b_cases = b_bad = ties_a = ties_b = 0
for rn in range(1, 9):
    for rd in range(rn + 1, 10):
        r = F(rn, rd)
        c1, c2 = (1 + r) / 2, 1 / (1 + r)
        for rho in [F(k, 3) for k in range(1, 25)] + [F(k, 2) for k in range(1, 9)]:
            W = r * rho / (1 + r)
            thetas = {F(j, 24) for j in range(24)} | {c1 % 1}
            # thetas making W - p == c2 (tie in K_inf) and p == -1/2
            thetas |= {(W - c2) % 1, F(1, 2)}
            for theta in sorted(thetas):
                K1 = lattice_min(h1, theta, r, rho)
                Ki = lattice_min(hi, theta, r, rho)
                # (a): tau1 = smallest lattice point > 0
                tau1 = theta if theta > 0 else theta + 1
                if 0 < tau1 <= rho:
                    a_cases += 1
                    ok = ((tau1 in K1) == (tau1 <= c1)) and (((tau1 - 1) in K1) == (tau1 >= c1))
                    a_bad += not ok; ties_a += (tau1 == c1)
                # (b): p = lattice floor of W
                p = W - ((W - theta) % 1)
                b_cases += 1
                ok = ((p in Ki) == (W - p <= c2 and p >= F(-1, 2))) and (((p + 1) in Ki) == (W - p >= c2 or p <= F(-1, 2)))
                ok = ok and Ki <= {p, p + 1}
                b_bad += not ok; ties_b += (W - p == c2) or (p == F(-1, 2))
out["A4_lemma23"] = {"a_cases": a_cases, "a_failures": a_bad, "a_tie_cases": ties_a,
                     "b_cases": b_cases, "b_failures": b_bad, "b_tie_cases": ties_b}
path = os.path.join(os.path.dirname(__file__), "..", "..", "data", "raw", "A1_A4_checks.json")
json.dump(out, open(path, "w"), indent=1, default=str); print(json.dumps(out, indent=1, default=str))
