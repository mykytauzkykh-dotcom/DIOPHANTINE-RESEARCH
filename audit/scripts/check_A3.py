"""Phase 5: A3 - Theorem 10(b) at integer breakpoint endpoints and at rho = 0, with strictly positive rational weights.
Uses the Phase 4 formula-free oracle.  Output: data/raw/A3_checks.json"""
import json, os, sys
from fractions import Fraction as F
from math import gcd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "verification", "v4"))
import oracle as O, formulas as Fm
res = {"integer_endpoint_cases": 0, "integer_endpoint_failures": 0, "rho0_cases": 0, "rho0_failures": 0, "examples": []}
weights = [(F(1), F(1)), (F(1), F(7, 3)), (F(5, 2), F(1)), (F(1), F(100)), (F(100), F(1))]
for a in range(-10, 11):
    for b in range(-10, 11):
        if a == 0 or b == 0:
            continue
        for c in range(-50, 51):
            if c % gcd(a, b):
                continue
            d = Fm.setup(a, b, c)
            u, v = d["u"], d["v"]
            if d["rho"] == 0:
                # rho = 0: P = {(0,0)}; every strictly positive weight pair must give it as the minimiser (l2 and linf)
                for wx, wy in weights:
                    res["rho0_cases"] += 1
                    ok = O.optima(a, b, c, "linf", wx, wy) == {(0, 0)} and O.optima(a, b, c, "l2", wx, wy) == {(0, 0)}
                    res["rho0_failures"] += not ok
                continue
            for k_end, other in ((d["lo"], d["hi"]), (d["hi"], d["lo"])):
                if k_end.denominator != 1:
                    continue
                k = int(k_end)
                s = (d["x0"] + k * d["bp"], d["y0"] - k * d["ap"])
                R = abs(k - other)                 # corrected threshold with f = 0
                end_is_y = (k_end == d["ky"])
                for mult in (F(1), F(2), F(10)):
                    big = R * mult
                    al, be = (F(1), big) if end_is_y else (big, F(1))   # large weight on the endpoint's breakpoint
                    res["integer_endpoint_cases"] += 1
                    ok = s in O.optima(a, b, c, "linf", al / u, be / v)
                    if not ok:
                        res["integer_endpoint_failures"] += 1
                        if len(res["examples"]) < 5: res["examples"].append((a, b, c, k, str(mult)))
out = os.path.join(HERE, "..", "..", "data", "raw", "A3_checks.json")
json.dump(res, open(out, "w"), indent=1, default=str); print(res)
