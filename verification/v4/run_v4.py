"""Phase 4.6 verification campaigns and mutation testing.

Usage (from the Phase 4 root):
    python3 -I verification/v4/run_v4.py full       -> verification/test_results_v4.json, data/raw/v4_*.json
    python3 -I verification/v4/run_v4.py mutation   -> data/raw/v4_mutation.json

Counting convention: an *instance* is a distinct input tuple (a, b, c) (plus weights where stated).
For each instance several *statements* are checked; we report instances and statement-checks separately.
Identical inputs are never re-counted.
"""
import json
import os
import random
import sys
import time
from fractions import Fraction as F
from math import gcd, floor, ceil

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import oracle as O       # noqa: E402
import formulas as Fm    # noqa: E402

ROOT = os.path.dirname(os.path.dirname(HERE))


class Tally:
    def __init__(self):
        self.instances = 0
        self.checks = {}
        self.examples = {}

    def check(self, name, ok, example=None):
        c = self.checks.setdefault(name, [0, 0])
        c[0] += 1
        if not ok:
            c[1] += 1
            self.examples.setdefault(name, [])
            if len(self.examples[name]) < 3:
                self.examples[name].append(example)

    def as_dict(self):
        return {"instances": self.instances,
                "statement_checks": {k: {"checked": v[0], "failures": v[1]} for k, v in sorted(self.checks.items())},
                "failure_examples": self.examples}


def int_weights(ratio):
    """Positive integers (wx, wy) with wx/wy = ratio (Fraction)."""
    ratio = F(ratio)
    return ratio.numerator, ratio.denominator


def instance_checks(T, a, b, c, fast=False, deep=True):
    try:
        return _instance_checks(T, a, b, c, fast, deep)
    except Exception as e:          # a crash under a mutant counts as a detected failure
        T.check("no exception", False, (a, b, c, type(e).__name__))
        return None, None


def _instance_checks(T, a, b, c, fast=False, deep=True):
    d = Fm.setup(a, b, c)
    P = O.pareto_fast(a, b, c) if fast else O.pareto(a, b, c)
    Pw = O.weak_pareto_fast(a, b, c) if fast else O.weak_pareto(a, b, c)
    ex = (a, b, c)
    T.check("T5 efficient set", P == Fm.pareto_set(d), ex)
    T.check("C6 cardinality", len(P) == Fm.count_P(d), ex)
    T.check("R7 weak efficient set", Pw == Fm.weak_pareto_set(d), ex)
    T.check("T14 |P|=1 criterion", (len(P) == 1) == Fm.unique_criterion(d), ex)
    if d["rho"] > 0:
        T.check("P8 frac(lo) for rational rho", Fm.frac_lo_rational(d) == Fm.frac(d["lo"]), ex)
        if Fm.prime_power(d["rho"].denominator):
            T.check("C9 prime-power denominator", Fm.count_prime_power(d) == len(P), ex)
    if not deep:
        return d, P
    u, v = d["u"], d["v"]
    # P15: definitely least solution exists (oracle scan of |x| <= u/2)
    S = O.solutions_in_x_window(a, b, c, u // 2)
    dl = any(2 * abs(x) <= u and 2 * abs(y) <= v for x, y in S)
    T.check("P15 definitely least <=> |P|=1", dl == (len(P) == 1), ex)
    # T10(a)
    K1, K2, Ki = (O.optima(a, b, c, n) for n in ("l1", "l2", "linf"))
    T.check("T10a strictly monotone minimisers in P", K1 <= P and K2 <= P, ex)
    T.check("T10a monotone norm has a minimiser in P", bool(Ki & P), ex)
    # T10(b) l2 reach via Prop 11 weight intervals (midpoint and endpoints)
    if d["rho"] > 0:
        kx, ky = d["kx"], d["ky"]
        for s in P:
            k = F(s[0] - d["x0"], d["bp"])
            lam = sorted([min(max((k + F(1, 2) - ky) / (kx - ky), F(0)), F(1)),
                          min(max((k - F(1, 2) - ky) / (kx - ky), F(0)), F(1))])
            pts = [(lam[0] + lam[1]) / 2] + [l for l in lam if 0 < l < 1]
            for lm in pts:
                if not (0 < lm < 1):
                    continue
                wx, wy = int_weights(F(v * v, u * u) * lm / (1 - lm))
                T.check("T10b/P11 weighted-l2 reaches each efficient point", s in O.optima(a, b, c, "l2", wx, wy), ex + (str(lm),))
            # T10(b) linf reach
            lo, hi = d["lo"], d["hi"]
            if lo < k < hi:
                # t_inf = (alpha kx + beta ky)/(alpha+beta) equals k for alpha = |k-ky|, beta = |k-kx|
                al, be = abs(k - ky), abs(k - kx)
            else:
                R = Fm.linf_boundary_ratio(d, k)
                lo_is_y = (lo == ky)
                near_lo = k <= lo
                weight_on_y = (near_lo and lo_is_y) or (not near_lo and not lo_is_y)
                al, be = (F(1), R) if weight_on_y else (R, F(1))
            wx, wy = al / u, be / v
            if wx <= 0 or wy <= 0:
                T.check("T10b weighted-linf reaches each efficient point", False, ex + ("nonpositive weight",))
                continue
            T.check("T10b weighted-linf reaches each efficient point", s in O.optima(a, b, c, "linf", wx, wy), ex + (str(wx), str(wy)))
        # T10(c): weighted l1 off the critical ratio
        cand = set()
        for t in (kx, ky):
            for kk in (floor(t), ceil(t)):
                cand.add((d["x0"] + kk * d["bp"], d["y0"] - kk * d["ap"]))
        reached = set()
        for wx in (1, 2, 3):
            for wy in (1, 2, 3):
                if wx * u == wy * v:
                    continue
                M = O.optima(a, b, c, "l1", wx, wy)
                reached |= M
                T.check("T10c weighted-l1 minimisers in the 4 candidates", M <= cand and M <= P, ex + (wx, wy))
        T.check("T10c at most 4 points reached off critical ratio", len(reached) <= 4, ex)
        # T12 and corrected C13 (unweighted, u != v)
        if u != v:
            Dfun, Efun, Ffun = Fm.bounds()
            r = F(min(u, v), max(u, v))
            t1 = kx if u > v else ky
            t2 = (u * u * kx + v * v * ky) / (u * u + v * v)
            ti = (u * kx + v * ky) / (u + v)
            for (A, B, ta, tb, bd, name) in ((K1, Ki, t1, ti, Dfun, "l1/linf"), (K1, K2, t1, t2, Efun, "l1/l2"), (K2, Ki, t2, ti, Ffun, "l2/linf")):
                if A & B:
                    T.check(f"T12 bound {name}", abs(ta - tb) <= bd(r) and abs(ta - tb) < F(3, 2), ex)
            Rr = F(max(u, v), min(u, v))
            if d["rho"] >= F(3, 2) * (1 + Rr * Rr):
                T.check("C13 (u!=v) l1/l2 cut-off", not (K1 & K2), ex)
            if d["rho"] >= F(3, 2) * (1 + Rr):
                T.check("C13 (u!=v) l1/linf cut-off", not (K1 & Ki), ex)
        else:
            Rr = F(1)
            if d["rho"] >= F(3, 2) * (1 + Rr):
                T.check("C13 WITHOUT u!=v (expected to fail: E2)", not (K1 & Ki), ex)
    return d, P


def campaign_exhaustive(A, C, deep=True):
    T = Tally()
    for a in range(-A, A + 1):
        for b in range(-A, A + 1):
            if a == 0 or b == 0:
                continue
            for c in range(-C, C + 1):
                if c % gcd(a, b):
                    continue
                T.instances += 1
                instance_checks(T, a, b, c, deep=deep)
    return T


def campaign_boundary(A, C):
    """Instances with a half-integer breakpoint (strict vs weak differ) or an l2 tie."""
    T = Tally()
    for a in range(1, A + 1):
        for b in range(1, A + 1):
            for c in range(1, C + 1):
                if c % gcd(a, b):
                    continue
                d = Fm.setup(a, b, c)
                u, v = d["u"], d["v"]
                t2 = (u * u * d["kx"] + v * v * d["ky"]) / (u * u + v * v)
                half = lambda t: (2 * t).denominator == 1 and t.denominator == 2
                if half(d["lo"]) or half(d["hi"]) or half(t2):
                    T.instances += 1
                    instance_checks(T, a, b, c, deep=False)
                    K2 = O.optima(a, b, c, "l2")
                    T.check("ties: l2 tie gives two minimisers", (len(K2) == 2) == half(t2), (a, b, c))
    return T


def campaign_random(n, bits_ab, rho_max, seed, deep):
    rng = random.Random(seed)
    T = Tally()
    seen = set()
    while T.instances < n:
        a = rng.randrange(1, 2 ** bits_ab) * rng.choice((1, -1))
        b = rng.randrange(1, 2 ** bits_ab) * rng.choice((1, -1))
        g = gcd(a, b)
        uv = abs(a * b) // (g * g)
        m = rng.randrange(0, rho_max * uv + 1)
        c = g * m * rng.choice((1, -1))
        if (a, b, c) in seen:
            continue
        seen.add((a, b, c))
        T.instances += 1
        d = Fm.setup(a, b, c)
        P = O.pareto_fast(a, b, c)
        ex = (a, b, c)
        T.check("T5 efficient set", P == Fm.pareto_set(d), ex)
        T.check("C6 cardinality", len(P) == Fm.count_P(d), ex)
        T.check("R7 weak efficient set", O.weak_pareto_fast(a, b, c) == Fm.weak_pareto_set(d), ex)
        T.check("T14 |P|=1 criterion", (len(P) == 1) == Fm.unique_criterion(d), ex)
        if d["rho"] > 0:
            T.check("P8 frac(lo) for rational rho", Fm.frac_lo_rational(d) == Fm.frac(d["lo"]), ex)
    return T


def campaign_rational(maxuv):
    """Adversarial exact rational rho: every coprime (u, v) with uv <= maxuv and both u, v > 1, every
    m in [1, 3uv]; signs of a and b both ways.  Checks P8 against the oracle's breakpoint and C9."""
    T = Tally()
    for u in range(2, maxuv + 1):
        for v in range(2, maxuv // u + 1):
            if gcd(u, v) != 1:
                continue
            for sa in (1, -1):
                for sb in (1, -1):
                    a, b = sa * v, sb * u
                    for m in range(1, 3 * u * v + 1):
                        c = m
                        T.instances += 1
                        try:
                            d = Fm.setup(a, b, c)
                            fl = Fm.frac_lo_rational(d)
                        except Exception as e:
                            T.check("no exception", False, (a, b, c, type(e).__name__))
                            continue
                        s0 = O.first_solution(a, b, c)
                        dx, dy = O.step(a, b)
                        kx_o, ky_o = F(-s0[0], dx), F(-s0[1], dy)              # oracle breakpoints (own parameter)
                        lo_o = min(kx_o, ky_o)
                        P = O.pareto(a, b, c)
                        T.check("P8 vs oracle breakpoint", fl == lo_o - floor(lo_o), (a, b, c))
                        q = d["rho"].denominator
                        if Fm.prime_power(q):
                            T.check("C9 prime power vs oracle |P|", Fm.count_prime_power(d) == len(P), (a, b, c))
                        else:
                            T.check("C6 composite q vs oracle |P|", Fm.count_P(d) == len(P), (a, b, c))
    return T


def campaign_period(A):
    T = Tally()
    for a in range(-A, A + 1):
        for b in range(-A, A + 1):
            if a == 0 or b == 0:
                continue
            g = gcd(a, b)
            u, v = abs(b) // g, abs(a) // g
            uv = u * v
            for start, kind in ((0, "one-sign"), (1, "one-sign"), (5, "one-sign"), (-uv + 1, "one-sign"), (-uv - 3, "one-sign"),
                                (-(uv // 2) - 1, "mixed")):
                if kind == "mixed" and uv < 3:
                    continue
                T.instances += 1
                tot = F(0)
                for m in range(start, start + uv):
                    c = g * m
                    tot += len(O.pareto(a, b, c)) - F(abs(m), uv) - 1
                ok = tot / uv == Fm.period_average_formula(u, v)
                T.check("T16 period average (one-sign blocks)" if kind == "one-sign" else "T16 mixed-sign blocks (hypothesis violated; failures expected)", ok, (a, b, start))
    return T


def campaign_degenerate(B, C):
    """Prop 22 (unrestricted): a = 0 != b with b | c; and c = 0 with ab != 0."""
    T = Tally()
    for b in range(-B, B + 1):
        if b == 0:
            continue
        for c in range(-C, C + 1):
            if c % b:
                continue
            T.instances += 1
            y = c // b
            xs = range(-3 * abs(y) - 5, 3 * abs(y) + 6)
            for wx, wy in ((1, 1), (2, 1), (1, 3)):
                l1 = min(wx * abs(x) + wy * abs(y) for x in xs)
                T.check("P22 a=0: unique l1 optimum x=0", [x for x in xs if wx * abs(x) + wy * abs(y) == l1] == [0], (0, b, c))
                li = min(max(wx * abs(x), wy * abs(y)) for x in xs)
                opt = [x for x in xs if max(wx * abs(x), wy * abs(y)) == li]
                T.check("P22 a=0: linf optima = {x : wx|x| <= wy|c/b|}", opt == [x for x in xs if wx * abs(x) <= wy * abs(y)], (0, b, c))
    for a in range(-6, 7):
        for b in range(-6, 7):
            if a * b == 0:
                continue
            T.instances += 1
            for n in ("l1", "l2", "linf"):
                T.check("P22 c=0: unique optimum (0,0)", O.optima(a, b, 0, n) == {(0, 0)}, (a, b, 0))
    return T


def run_full():
    out, t0 = {}, time.time()
    out["exhaustive_A10_C50"] = campaign_exhaustive(10, 50).as_dict(); print("exhaustive done", round(time.time() - t0))
    out["boundary_A30_C300"] = campaign_boundary(30, 300).as_dict(); print("boundary done", round(time.time() - t0))
    out["random_17bit_rho30_seed20261130"] = campaign_random(3000, 17, 30, 20261130, deep=False).as_dict()
    out["random_256bit_rho10_seed20261131"] = campaign_random(300, 256, 10, 20261131, deep=False).as_dict(); print("random done", round(time.time() - t0))
    out["rational_uv_le_60"] = campaign_rational(60).as_dict(); print("rational done", round(time.time() - t0))
    out["period_A8"] = campaign_period(8).as_dict()
    out["degenerate"] = campaign_degenerate(12, 60).as_dict()
    out["seconds"] = round(time.time() - t0, 1)
    return out


MUTANTS = {
    "M1 closed window in Theorem 5": "closed_window",
    "M2 floor instead of ceil in Corollary 6": "count_floor",
    "M3 {lo} instead of {lo-1/2} in Corollary 6": "count_frac_lo",
    "M4 strict < instead of <= in Theorem 14": "strict_unique",
    "M5 swapped denominator split in Proposition 8": "swap_split",
    "M6 missing gcd normalisation": "no_gcd_norm",
    "M7 Phase-3 (wrong) weight threshold in Theorem 10(b) proof (E1)": "phase3_E1",
    "M8 sign error in Theorem 16": "avg_sign",
    "M9 D(r) lowered by 1/100 in Theorem 12": "tight_D",
    "M10 E(r) replaced by 1 + r/3": "tight_E",
    "M11 uniform bound 7/5 instead of 3/2": "uniform_bound_strict",
}


def run_mutation():
    res = {}
    def suite():
        T1 = campaign_exhaustive(7, 30)
        T2 = campaign_rational(30)
        T3 = campaign_period(5)
        fails = 0
        detail = {}
        for T in (T1, T2, T3):
            for k, (n, f) in T.checks.items():
                if "expected to fail" in k or "failures expected" in k:
                    continue
                if f:
                    detail[k] = detail.get(k, 0) + f
                fails += f
        return fails, detail
    Fm.CFG.clear()
    base_fail, base_detail = suite()
    res["baseline (no mutation)"] = {"failing_checks": base_fail, "by_statement": base_detail}
    for name, flag in MUTANTS.items():
        Fm.CFG.clear(); Fm.CFG[flag] = True
        f, det = suite()
        res[name] = {"killed": f > 0, "failing_checks": f, "by_statement": det}
        print(name, f)
    Fm.CFG.clear()
    return res


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "full"
    os.makedirs(os.path.join(ROOT, "data", "raw"), exist_ok=True)
    if mode == "full":
        r = run_full()
        json.dump(r, open(os.path.join(ROOT, "verification", "test_results_v4.json"), "w"), indent=1, default=str)
    else:
        r = run_mutation()
        json.dump(r, open(os.path.join(ROOT, "data", "raw", "v4_mutation.json"), "w"), indent=1, default=str)
    print(json.dumps(r, indent=1, default=str)[:6000])
