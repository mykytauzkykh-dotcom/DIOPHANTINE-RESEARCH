"""Implementations of the statements under test (Phase 4.6).  Each function can be mutated (see mutants.py)."""
from fractions import Fraction as F
from math import gcd, floor, ceil

CFG = {}          # mutation switches, set by mutants.py


def ext_gcd(a, b):
    x0, y0, x1, y1 = 1, 0, 0, 1
    while b:
        q, a, b = a // b, b, a % b
        x0, x1 = x1, x0 - q * x1
        y0, y1 = y1, y0 - q * y1
    return a, x0, y0


def setup(a, b, c):
    g, s, t = ext_gcd(abs(a), abs(b))
    s *= 1 if a > 0 else -1
    t *= 1 if b > 0 else -1
    if CFG.get("no_gcd_norm"):
        g_used = 1
    else:
        g_used = g
    x0, y0 = s * (c // g), t * (c // g)
    ap, bp = a // g_used, b // g_used
    kx, ky = F(-x0, bp), F(y0, ap)
    lo, hi = min(kx, ky), max(kx, ky)
    u, v = abs(bp), abs(ap)
    rho = F(abs(c), abs(a * b) // g)          # |c| / lcm
    if CFG.get("no_gcd_norm"):
        rho = F(abs(c), abs(a * b))
    return dict(g=g, x0=x0, y0=y0, ap=a // g, bp=b // g, kx=kx, ky=ky, lo=lo, hi=hi, u=abs(b // g), v=abs(a // g), rho=rho)


def sol(d, k):
    return (d["x0"] + k * d["bp"], d["y0"] - k * d["ap"])


def frac(t):
    return t - floor(t)


def pareto_set(d):
    a_, b_ = d["lo"] - F(1, 2), d["hi"] + F(1, 2)
    if CFG.get("closed_window"):
        ks = range(ceil(a_), floor(b_) + 1)
    else:
        ks = [k for k in range(floor(a_), ceil(b_) + 1) if a_ < k < b_]
    return {sol(d, k) for k in ks}


def weak_pareto_set(d):
    a_, b_ = d["lo"] - F(1, 2), d["hi"] + F(1, 2)
    return {sol(d, k) for k in range(ceil(a_), floor(b_) + 1)}


def count_P(d):
    if CFG.get("count_floor"):
        return floor(frac(d["lo"] - F(1, 2)) + d["rho"]) + 1
    if CFG.get("count_frac_lo"):
        return ceil(frac(d["lo"]) + d["rho"])
    return ceil(frac(d["lo"] - F(1, 2)) + d["rho"])


def unique_criterion(d):
    t = d["rho"] + frac(d["lo"] - F(1, 2))
    return t < 1 if CFG.get("strict_unique") else t <= 1


def frac_lo_rational(d):
    """Proposition 8."""
    rho = d["rho"]
    mu, q = rho.numerator, rho.denominator
    D_lo, D_hi = (d["u"], d["v"]) if d["lo"] == d["kx"] else (d["v"], d["u"])
    q1, q2 = gcd(q, D_lo), gcd(q, D_hi)
    if CFG.get("swap_split"):
        q1, q2 = q2, q1
    if q1 == 1:
        return F(0)
    inv = pow(q2, -1, q1)
    return frac(F(-mu * inv, q1))


def prime_power(q):
    if q == 1:
        return True
    p = next(p for p in range(2, q + 1) if q % p == 0)
    while q % p == 0:
        q //= p
    return q == 1


def count_prime_power(d):
    rho = d["rho"]
    return floor(rho) + 1 + (1 if frac(rho) > F(1, 2) else 0)


def linf_boundary_ratio(d, k):
    """Weight ratio beta/alpha (beta on the lo-breakpoint) making k = floor(lo) (or ceil(hi)) a weighted-linf
    minimiser.  Correct (E1) threshold |k - k_other| / (1 - f); Phase 3 threshold |k+1-k_other|/(1-2f) when mutated."""
    if k <= d["lo"]:
        f = d["lo"] - k
        other = d["hi"]
        if CFG.get("phase3_E1"):
            return (abs(k + 1 - other) / (1 - 2 * f)) + F(1, 10**6)
        return abs(k - other) / (1 - f)
    f = k - d["hi"]
    other = d["lo"]
    if CFG.get("phase3_E1"):
        return (abs(k - 1 - other) / (1 - 2 * f)) + F(1, 10**6)
    return abs(k - other) / (1 - f)


def period_average_formula(u, v):
    if CFG.get("avg_sign"):
        return F(1, 2 * u) if u % 2 == 0 else F(1, 2 * v) if v % 2 == 0 else F(0)
    return -F(1, 2 * u) if u % 2 == 0 else -F(1, 2 * v) if v % 2 == 0 else F(0)


def bounds():
    D = lambda r: (1 + r) / 2 + 1 / (1 + r)
    E = lambda r: 1 + r / 2
    Fb = lambda r: F(1, 2) + 1 / (1 + r)
    if CFG.get("tight_D"):
        D = lambda r: (1 + r) / 2 + 1 / (1 + r) - F(1, 100)
    if CFG.get("tight_E"):
        E = lambda r: 1 + r / 3
    if CFG.get("uniform_bound_strict"):     # claim every distance < 7/5 (wrong constant)
        D = E = Fb = lambda r: F(7, 5)
    return D, E, Fb
