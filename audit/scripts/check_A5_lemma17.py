"""Phase 5 A5: exact check of the Lemma 17 bound |P((rho,theta) in B) - area/(rho2-rho1)| <= 1/l + 6/((rho2-rho1) s)
for many (a,b), bands including rho1 = 0 (m = 0 present), and rectangles including degenerate ones (rho_a = rho_b,
gamma = delta) and closed endpoints hitting grid values.  theta is computed from first principles (oriented offset).
Output: data/raw/A5_lemma17_checks.json"""
import json, os, sys, itertools
from fractions import Fraction as F
from math import gcd, floor, ceil
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "verification", "v4"))
import formulas as Fm
def theta_of(a, b, m):
    g = gcd(a, b); d = Fm.setup(a, b, g * m)
    u, v = d["u"], d["v"]
    kst, oth = (d["kx"], d["ky"]) if u > v else (d["ky"], d["kx"])
    sigma = 1 if (oth - kst) >= 0 else -1
    return (-sigma * kst) % 1
res = {"cases": 0, "failures": 0, "max_ratio_err_to_bound": 0.0, "degenerate_rectangles": 0}
for a, b in [(3, 5), (5, 3), (-4, 7), (7, 9), (2, 11), (12, 5), (13, 8), (6, -10), (21, 4), (9, 25)]:
    g = gcd(a, b); u, v = abs(b) // g, abs(a) // g
    if u == v: continue
    l, s = max(u, v), min(u, v)
    for (r1, r2) in [(F(0), F(1)), (F(0), F(3)), (F(1, 2), F(2)), (F(1), F(5, 2)), (F(0), F(1, 3) + F(2, u * v))]:
        Y = (r2 - r1) * u * v
        if Y < 2: continue
        J = [m for m in range(ceil(r1 * u * v), floor(r2 * u * v) + 1)]
        data = [(F(m, u * v), theta_of(a, b, m)) for m in J]
        rhos = sorted({r1, r2, (r1 + r2) / 2, r1 + (r2 - r1) / 3})
        grid = [F(j, 2 * l) for j in range(0, 2 * l)] + [F(1, 3), F(2, 7)]
        for ra, rb in itertools.combinations_with_replacement(rhos, 2):
            for ga, gb in itertools.combinations_with_replacement(sorted(set(sorted(set(grid))[:: max(1, len(grid) // 8)] + [F(1, 2)])), 2):
                if gb >= 1: continue
                cnt = sum(1 for rho, th in data if ra <= rho <= rb and ga <= th <= gb)
                err = abs(F(cnt, len(J)) - (rb - ra) * (gb - ga) / (r2 - r1))
                bound = F(1, l) + F(6) / ((r2 - r1) * s)
                res["cases"] += 1; res["failures"] += err > bound
                res["degenerate_rectangles"] += (ra == rb) or (ga == gb)
                res["max_ratio_err_to_bound"] = max(res["max_ratio_err_to_bound"], float(err / bound))
out = os.path.join(HERE, "..", "..", "data", "raw", "A5_lemma17_checks.json")
json.dump(res, open(out, "w"), indent=1); print(res)
