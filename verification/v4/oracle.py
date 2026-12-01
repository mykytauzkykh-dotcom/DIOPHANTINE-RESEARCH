"""Formula-free brute-force oracle (Phase 4.6).

Uses only: divisibility, the classical description of the solution set as one arithmetic progression
(step (b/g, -a/g)), and direct evaluation of objectives.  It never uses breakpoints, rho, windows of the
form (lo-1/2, hi+1/2), or any statement under test.

Certified search windows (proofs in INDEPENDENT_VERIFICATION_V4.md, section 2):
  * Pareto/efficient set: let Y0 = min |y| over all solutions (found by scanning the progression from a
    solution with |y| minimal, see min_abs_y) and X0 = min |x| among solutions with |y| = Y0. Every
    efficient solution has |x| <= X0, otherwise a solution with |y| = Y0 and |x| = X0 dominates it.
  * Weakly efficient set: window |x| <= Xmax, the largest |x| among solutions with |y| = Y0 (see weak_pareto).
  * Norm minimisers (weights >= 1): N(s) <= N(s0) for a known solution s0, and N(s) >= max(|x|,|y|) for
    l1, linf (and N(s) >= max(x^2, y^2) for squared l2) when all weights are >= 1.
"""
from math import gcd, isqrt


def first_solution(a, b, c):
    """Any integer solution, by scanning x over one period of residues (needs b != 0)."""
    g = gcd(a, b)
    if c % g:
        return None
    m = abs(b) // g
    for x in range(m):
        if (c - a * x) % b == 0:
            return x, (c - a * x) // b
    raise AssertionError("unreachable")


def step(a, b):
    g = gcd(a, b)
    return b // g, -(a // g)


def solutions_in_x_window(a, b, c, X):
    """All solutions with |x| <= X (finite list of tuples)."""
    s = first_solution(a, b, c)
    if s is None:
        return []
    dx, dy = step(a, b)
    T = (X + abs(s[0])) // abs(dx) + 1        # |x| <= X forces |t| <= T
    out = []
    for t in range(-T, T + 1):
        x, y = s[0] + t * dx, s[1] + t * dy
        if abs(x) <= X:
            out.append((x, y))
    return out


def min_abs_y(a, b, c):
    """(Y0, Xmin, Xmax): minimal |y| over all solutions, and the min / max of |x| among solutions with
    |y| = Y0 (at most two such solutions).  Scans Y = 0, 1, ...: a solution with y = +-Y exists iff
    a | c - b y.  Terminates within |a|/g steps."""
    g = gcd(a, b)
    for Y in range(0, abs(a) // g + 1):
        xs = [((c - b * y) // a) for y in {Y, -Y} if (c - b * y) % a == 0]
        if xs:
            return Y, min(abs(x) for x in xs), max(abs(x) for x in xs)
    raise AssertionError("unreachable")


def dominates(s, t):
    return abs(s[0]) <= abs(t[0]) and abs(s[1]) <= abs(t[1]) and (abs(s[0]), abs(s[1])) != (abs(t[0]), abs(t[1]))


def pareto(a, b, c):
    Y0, X0, _ = min_abs_y(a, b, c)
    S = solutions_in_x_window(a, b, c, X0)
    return {s for s in S if not any(dominates(t, s) for t in S)}


def weak_pareto(a, b, c):
    """Weakly efficient: no solution strictly smaller in BOTH coordinates.  Window |x| <= Xmax: a solution with
    |x| > Xmax has |y| > Y0 (all solutions with |y| = Y0 have |x| <= Xmax) and |x| > Xmin, so the solution
    (Xmin, Y0) is strictly smaller in both coordinates."""
    Y0, Xmin, Xmax = min_abs_y(a, b, c)
    S = solutions_in_x_window(a, b, c, Xmax)
    strict = lambda s, t: abs(s[0]) < abs(t[0]) and abs(s[1]) < abs(t[1])
    return {s for s in S if not any(strict(t, s) for t in S)}


def norm_value(norm, s, wx=1, wy=1):
    x, y = abs(s[0]), abs(s[1])
    if norm == "l1":
        return wx * x + wy * y
    if norm == "l2":
        return wx * x * x + wy * y * y          # squared, same minimisers
    return max(wx * x, wy * y)


def optima(a, b, c, norm, wx=1, wy=1):
    """Integer minimisers for positive weights (integers or Fractions >= any positive value)."""
    s0 = first_solution(a, b, c)
    wmin = min(wx, wy)
    from fractions import Fraction
    wx, wy = Fraction(wx) / wmin, Fraction(wy) / wmin   # exact; minimisers are invariant under common scaling
    wmin = 1
    v0 = norm_value(norm, s0, wx, wy)
    if norm == "l2":
        X = isqrt(int(v0 / wmin)) + 1
    else:
        X = int(v0 / wmin) + 1
    if X > 100_000:
        raise OverflowError("search window too large (only reachable with extreme weight ratios)")
    S = solutions_in_x_window(a, b, c, X)
    vals = {s: norm_value(norm, s, wx, wy) for s in S}
    m = min(vals.values())
    return {s for s, v in vals.items() if v == m}


# ---------------------------------------------------------------------------------------------
# Fast variants for large integers (still formula-free: only modular inverses and divisibility).
def first_solution_fast(a, b, c):
    g = gcd(a, b)
    if c % g:
        return None
    a1, b1, c1 = a // g, b // g, c // g
    u = abs(b1)
    x = (c1 * pow(a1, -1, u)) % u if u > 1 else 0          # a1 x = c1 (mod b1)
    assert (c - a * x) % b == 0
    return x, (c - a * x) // b


def min_abs_y_fast(a, b, c):
    g = gcd(a, b)
    a1, b1, c1 = a // g, b // g, c // g
    v = abs(a1)
    y0 = (c1 * pow(b1, -1, v)) % v if v > 1 else 0         # admissible y form the class y0 mod v
    cands = {y0, y0 - v} if v > 1 else {0}
    Y = min(abs(y) for y in cands)
    xs = [(c - b * y) // a for y in (Y, -Y) if (c - b * y) % a == 0]
    return Y, min(abs(x) for x in xs), max(abs(x) for x in xs)


def solutions_in_x_window_fast(a, b, c, X):
    s = first_solution_fast(a, b, c)
    dx, dy = step(a, b)
    # integer range of t with -X <= s0 + t dx <= X
    if dx > 0:
        t1, t2 = -((X + s[0]) // dx), (X - s[0]) // dx
    else:
        t1, t2 = -((X - s[0]) // (-dx)), (X + s[0]) // (-dx)
    out = []
    for t in range(t1 - 1, t2 + 2):
        x, y = s[0] + t * dx, s[1] + t * dy
        if abs(x) <= X:
            out.append((x, y))
    return out


def pareto_fast(a, b, c):
    Y0, X0, _ = min_abs_y_fast(a, b, c)
    S = solutions_in_x_window_fast(a, b, c, X0)
    return {s for s in S if not any(dominates(t, s) for t in S)}


def weak_pareto_fast(a, b, c):
    Y0, Xmin, Xmax = min_abs_y_fast(a, b, c)
    S = solutions_in_x_window_fast(a, b, c, Xmax)
    strict = lambda s, t: abs(s[0]) < abs(t[0]) and abs(s[1]) < abs(t[1])
    return {s for s in S if not any(strict(t, s) for t in S)}
