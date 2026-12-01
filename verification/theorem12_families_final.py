"""Phase 5: final check of the three extremal families of Theorem 12.
(A) Symbolic part: every algebraic identity (identities containing |.| are first reduced to rational
    identities using the sign pattern valid for all n >= 1, e.g. 3n+1 < c/(n+1) < 3n+2) used in the proofs is verified as a polynomial identity by exact
    evaluation at more points than its degree (a nonzero polynomial of degree <= D has at most D roots; bivariate
    identities are checked on a (D+1)x(D+1) grid, which suffices by the same argument applied in each variable).
(B) Computational part: for every n in range, integer minimisers are found by brute force in a certified window
    (any solution s0 gives the bound max(|x|,|y|) <= N(s0); we take s0 = the claimed common optimum, which makes the
    window small but does not presuppose that it is optimal), and real minimisers by first principles.
Output: data/raw/theorem12_families_final.json"""
import json, os, time
from fractions import Fraction as F
from math import gcd
OUT = {}
# ------------------------------------------------------------------ (A) identities
def identity(name, lhs, rhs, deg, var2=False):
    pts = range(3, 3 + deg + 2)
    ok = True
    for n in pts:
        if var2:
            for k in range(3, 3 + deg + 2):
                ok &= lhs(F(n), F(k)) == rhs(F(n), F(k))
        else:
            ok &= lhs(F(n)) == rhs(F(n))
    OUT.setdefault("identities", {})[name] = ok
# family 1 (j = (n+1)/2, q = n + j, c = n^2 + (n+1)^2/2)
j = lambda n: (n + 1) / 2; q = lambda n: n + j(n); c1 = lambda n: n * n + (n + 1) ** 2 / 2
identity("F1 c = qn + j", c1, lambda n: q(n) * n + j(n), 2)
identity("F1 h1(q) - h1(q+1) = 2j - n - 1 = 0", lambda n: (q(n) + j(n)) - (q(n) + 1 + n - j(n)), lambda n: F(0), 1)
identity("F1 q(n+1) - c = n", lambda n: q(n) * (n + 1) - c1(n), lambda n: n, 2)
identity("F1 c - (q-1)(n+1) = 1", lambda n: c1(n) - (q(n) - 1) * (n + 1), lambda n: F(1), 2)
identity("F1 c - n(q-1) = n + j = q", lambda n: c1(n) - n * (q(n) - 1), lambda n: q(n), 2)
identity("F1 distance: 2c = 3n(n+1) - (n-1), i.e. c/(n(n+1)) = 3/2 - (n-1)/(2n(n+1))", lambda n: 2 * c1(n), lambda n: 3 * n * (n + 1) - (n - 1), 2)
identity("F1 distance equals D(1/n)", lambda n: c1(n) / (n * (n + 1)), lambda n: (1 + 1 / n) / 2 + 1 / (1 + 1 / n), 4)
# family 2 (c = 3n^2 + 4n + 2, u = n+1 dominant, v = n)
c2 = lambda n: 3 * n * n + 4 * n + 2
identity("F2 c = (n+1)(3n+1) + 1", c2, lambda n: (n + 1) * (3 * n + 1) + 1, 2)
identity("F2 c = n(3n+4) + 2", c2, lambda n: n * (3 * n + 4) + 2, 2)
identity("F2 h1(3n+1) = 3n+3", lambda n: (n + 1) * abs(3 * n + 1 - c2(n) / (n + 1)) + n * abs(3 * n + 1 - c2(n) / n), lambda n: 3 * n + 3, 3)
identity("F2 h1(3n+2) = 3n+2", lambda n: (n + 1) * abs(3 * n + 2 - c2(n) / (n + 1)) + n * abs(3 * n + 2 - c2(n) / n), lambda n: 3 * n + 2, 3)
identity("F2 t2 = 3n+2 + (n^2+n)/(2n^2+2n+1)", lambda n: c2(n) * (2 * n + 1) / (2 * n * n + 2 * n + 1), lambda n: 3 * n + 2 + (n * n + n) / (2 * n * n + 2 * n + 1), 4)
identity("F2 t2 - t1 = 1 + (n^2+n)/(2n^2+2n+1) - 1/(n+1)", lambda n: c2(n) * (2 * n + 1) / (2 * n * n + 2 * n + 1) - c2(n) / (n + 1), lambda n: 1 + (n * n + n) / (2 * n * n + 2 * n + 1) - 1 / (n + 1), 5)
# family 3 (bivariate in n, k; c = k(n+1) - n)
c3 = lambda n, k: k * (n + 1) - n
identity("F3 t_inf = k - n/(n+1)", lambda n, k: c3(n, k) / (n + 1), lambda n, k: k - n / (n + 1), 3, True)
identity("F3 n(k-1) - c = -k", lambda n, k: n * (k - 1) - c3(n, k), lambda n, k: -k, 3, True)
identity("F3 nk - c = n - k", lambda n, k: n * k - c3(n, k), lambda n, k: n - k, 3, True)
identity("F3 t2 - k = (k(n-1) - n^2)/(n^2+1)", lambda n, k: n * c3(n, k) / (n * n + 1) - k, lambda n, k: (k * (n - 1) - n * n) / (n * n + 1), 4, True)
# ------------------------------------------------------------------ (B) brute force
def line(a, b, c):
    for x0 in range(abs(b)):
        if (c - a * x0) % b == 0:
            g = gcd(a, b); return x0, (c - a * x0) // b, b // g, -(a // g)
def val(norm, x, y):
    return abs(x) + abs(y) if norm == "l1" else x * x + y * y if norm == "l2" else max(abs(x), abs(y))
def optima(L, norm, s0):
    x0, y0, dx, dy = L
    v0 = val(norm, *s0)
    R = v0 if norm != "l2" else int(v0 ** 0.5) + 2
    T = (R + abs(x0)) // abs(dx) + 1
    best, arg = None, set()
    for t in range(-T, T + 1):
        x, y = x0 + t * dx, y0 + t * dy
        if abs(x) > R: continue
        v = val(norm, x, y)
        if best is None or v < best: best, arg = v, {(x, y)}
        elif v == best: arg.add((x, y))
    return arg
def real_min(L, norm):
    x0, y0, dx, dy = L
    if norm == "l2": return F(-(x0 * dx + y0 * dy), dx * dx + dy * dy)
    zx, zy = F(-x0, dx), F(-y0, dy); cands = [zx, zy]
    if norm == "linf":
        for s in (1, -1):
            den = dx - s * dy
            if den: cands.append(F(-(x0 - s * y0), den))
    f = (lambda t: abs(x0 + t * dx) + abs(y0 + t * dy)) if norm == "l1" else (lambda t: max(abs(x0 + t * dx), abs(y0 + t * dy)))
    m = min(f(t) for t in cands); mins = {t for t in cands if f(t) == m}
    assert len(mins) == 1; return mins.pop()
t0 = time.time(); rows = []; fails = 0; NMAX = 600
for n in range(2, NMAX + 1):
    fams = []
    if n % 2 == 1 and n >= 3:
        cc = n * n + (n + 1) ** 2 // 2; qq = n + (n + 1) // 2
        fams.append(("l1/linf", n, 1, cc, ("l1", "linf"), (qq, cc - n * qq), F(3, 2) - F(n - 1, 2 * n * (n + 1)), None))
    cc = 3 * n * n + 4 * n + 2
    fams.append(("l1/l2", n, n + 1, cc, ("l1", "l2"), (-cc + (3 * n + 2) * (n + 1), cc - (3 * n + 2) * n),
                 1 + F(n * n + n, 2 * n * n + 2 * n + 1) - F(1, n + 1), None))
    kn = (3 * n * n + 1) // (2 * (n - 1)); cc = kn * (n + 1) - n
    fams.append(("l2/linf", n, 1, cc, ("l2", "linf"), (kn, cc - n * kn), None, F(3, 2) - F(1, n + 1) - F(n - 1, n * n + 1)))
    for name, a, b, c, (p, qn), s0, closed, lower in fams:
        L = line(a, b, c)
        Kp, Kq = optima(L, p, s0), optima(L, qn, s0)
        common = s0 in Kp and s0 in Kq
        d = abs(real_min(L, p) - real_min(L, qn))
        ok = common and d < F(3, 2) and (closed is None or d == closed) and (lower is None or d > lower)
        fails += not ok
        if n in (2, 3, 5, 11, 101, 301, 599, 600): rows.append({"family": name, "n": n, "equation": f"{a}x+{b}y={c}", "common_optimum": s0,
                                                         "K_p": sorted(Kp), "K_q": sorted(Kq), "distance": str(d), "gap_to_3/2": str(F(3, 2) - d)})
OUT["brute_force"] = {"nmax": NMAX, "family_members_checked": sum(1 for n in range(2, NMAX + 1)) * 2 + sum(1 for n in range(3, NMAX + 1, 2)),
                      "failures": fails, "seconds": round(time.time() - t0, 1), "sample_rows": rows}
json.dump(OUT, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "raw", "theorem12_families_final.json"), "w"), indent=1, default=str)
print(json.dumps({k: v for k, v in OUT.items() if k != "brute_force"}, indent=1)); print({k: v for k, v in OUT["brute_force"].items() if k != "sample_rows"})
