"""Recompute the worked examples of the report and two errors that our agents missed. Standard library only.

1. Equitable facility location (IJCAI 2025, Theorem 4): MIDORNEAREST at locations 0, 0, 0, 1/2, 1/2, and at 0, 0, 1/2, 1/2.
2. Bayes consistency of a robust classifier (ICML 2026, Theorem 6.1), in the Gaussian case alpha = 2 that the theorem
   allows: two classes on the line, centres 0 and 1, scatter 1 in both classes, priors 1/3 and 2/3. The sign of the error
   at x = 0 is also computed for alpha below 2, with floating-point numbers. Then equal priors, one centre, scatters 1 and 4.
3. A miss: the ranks of a Tucker model follow from its mean and second moments (AISTATS 2026).
4. A miss: three tokens whose energy never reaches the minimum (ICML 2026, Theorem 3.1).
"""
from fractions import Fraction as F
from itertools import product
from math import cos, erf, exp, gamma, isqrt, log, pi, sqrt


def complemented_gini(xs, facility):
    u = [1 - abs(x - facility) for x in xs]
    return 1 - F(sum(abs(a - b) for a, b in product(u, u)), 2 * len(u) * sum(u))


def mid_or_nearest(xs):
    lo, hi = min(xs), max(xs)
    return hi if hi < F(1, 2) else lo if lo > F(1, 2) else F(1, 2)


def claimed_bound(n):
    return F(n * n + n, n * n + 1)


for at_0, at_half, value in ((3, 2, F(29, 35)), (2, 2, F(5, 6))):
    xs = [F(0)] * at_0 + [F(1, 2)] * at_half
    got, best, claimed = complemented_gini(xs, mid_or_nearest(xs)), complemented_gini(xs, F(1, 4)), claimed_bound(len(xs))
    print(f"1. {len(xs)} agents: mechanism {got}, facility at 1/4 gives {best}, ratio {best / got}, claimed bound {claimed}, broken: {best / got > claimed}")
    assert got == value and best == 1 and best / got > claimed
assert claimed_bound(5) == F(15, 13) and F(35, 29) > F(6, 5) == max(claimed_bound(n) for n in range(1, 1000))

# Characteristic function exp(-t^2) is a normal law with variance 2; with variance 1 the argument is the same.
for var in (2, 1):
    bayes = log(2) - (1 - 0) / (2 * var)  # log posterior odds of class 1 at x = 0
    method = log(2) - (2 + 1) / 2 * log(2)  # the printed discriminant's log odds at x = 0: -(alpha + p)/2 log(1 + D) + log prior
    assert bayes > 0 > method

    def cdf(x, m):
        return 0.5 * (1 + erf((x - m) / sqrt(2 * var)))

    # The method picks class 0 where (1+(x-1)^2)/(1+x^2) > 2^(2/3), an interval; Bayes picks class 0 left of one cut.
    c = 2 ** (2 / 3)
    d = sqrt(4 + 4 * (c - 1) * (2 - c))
    left, right = (-2 - d) / (2 * (c - 1)), (-2 + d) / (2 * (c - 1))
    cut = (1 - 2 * var * log(2)) / 2
    assert left < cut < right

    def err0(a, b):  # mass lost by calling class 0 on [a, b] instead of class 1
        return 2 / 3 * (cdf(b, 1) - cdf(a, 1)) - 1 / 3 * (cdf(b, 0) - cdf(a, 0))

    excess = err0(cut, right) + (1 / 3 * cdf(left, 0) - 2 / 3 * cdf(left, 1))
    bayes_risk = 1 / 3 * (1 - cdf(cut, 0)) + 2 / 3 * cdf(cut, 1)
    print(f"2. variance {var}: Bayes log odds at 0 {bayes:+.3f}, method {method:+.3f}; method picks class 0 on ({left:.3f}, {right:.3f}), "
          f"Bayes left of {cut:.3f}; risk: Bayes {bayes_risk:.4f}, method {bayes_risk + excess:.4f}")
    assert excess > 0


def stable_density(x, alpha, steps=200_000, end=60.0):
    """Density of the symmetric stable law with characteristic function exp(-|t|^alpha), by the trapezoidal rule."""
    h = end / steps
    return h / pi * (0.5 + sum(cos(x * i * h) * exp(-((i * h) ** alpha)) for i in range(1, steps)))


for alpha in (1.9, 1.5, 1.1):
    at0, at1 = stable_density(0, alpha), stable_density(1, alpha)
    assert abs(at0 - gamma(1 + 1 / alpha) / pi) < 1e-7  # the closed form at the centre checks the integration
    bayes, method = log(2) + log(at1 / at0), log(2) * (1 - alpha) / 2
    print(f"   alpha {alpha}: Bayes log odds at 0 {bayes:+.3f}, method {method:+.3f}")
    assert bayes > 0 > method


def switch(score):
    """The |x| at which the class with scatter 4 takes over from the class with scatter 1; same centre, equal priors."""
    lo, hi = 0.0, 5.0
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if score(mid, 1) > score(mid, 4) else (lo, mid)
    return lo


method = switch(lambda x, s: -1.5 * log(1 + x * x / s) - 0.5 * log(s))
bayes = switch(lambda x, s: -x * x / (4 * s) - 0.5 * log(s))  # the normal law with variance 2 s
print(f"   equal priors, one centre, scatters 1 and 4: the method switches at |x| = {method:.2f}, the best rule at {bayes:.2f}")
assert (round(method, 2), round(bayes, 2)) == (0.99, 1.92)


# 3. The miss reported in the section on the Formal Papers comparison (AISTATS 2026, Theorem on Tucker ranks). The paper
# says that the ranks of a Tucker model cannot be read off the second moments. Compute those moments from the definition
# (independent core entries and factor entries, two observations that share the indices in `shared`) and read the ranks off.
def tucker_ratio(shared, ranks, g, c):
    """E[Y Y'] / E[Y]^2; g and c[m] are the variance over the squared mean of the core and of the factor entries of mode m."""
    total = F(0)
    cells = list(product(*(range(r) for r in ranks)))
    for k, l in product(cells, cells):
        term = 1 + (g if k == l else 0)
        for m in shared:
            term *= 1 + (c[m] if k[m] == l[m] else 0)
        total += term
    return total / len(cells) ** 2


def ranks_from_moments(D):
    """Invert D[S] for |S| <= 2. With x = r / (1 + g0 r) and y = x - 1/(1 + g0) >= 0, every pair gives g0 (1 + g0) y_p y_q."""
    g0 = D[()] - 1
    s = [D[(p,)] - D[()] for p in range(3)]
    A = {(p, q): (D[(p, q)] - D[(p,)] - D[(q,)] + D[()]) / (s[p] * s[q]) - 1 / (1 + g0) for p in range(3) for q in range(p + 1, 3)}
    out = []
    for p in range(3):
        q, t = [m for m in range(3) if m != p]
        y2 = A[tuple(sorted((p, q)))] * A[tuple(sorted((p, t)))] / A[(q, t)] / (g0 * (1 + g0))
        y = F(isqrt(y2.numerator), isqrt(y2.denominator))
        assert y * y == y2  # the square root is rational, so nothing is rounded
        x = y + 1 / (1 + g0)
        out.append(x / (1 - g0 * x))
    return out


for ranks, g, c in (((2, 3, 4), F(1, 2), (F(1), F(2), F(1, 3))), ((3, 2, 2), F(5), (F(1, 7), F(1), F(4))), ((4, 2, 3), F(1, 9), (F(3), F(3), F(3)))):
    D = {S: tucker_ratio(S, ranks, g, c) for S in ((), (0,), (1,), (2,), (0, 1), (0, 2), (1, 2))}
    got = ranks_from_moments(D)
    print(f"3. Tucker ranks {ranks} recovered from the mean and the second moments: {[str(x) for x in got]}")
    assert got == list(ranks)


# 4. A false theorem that others confirmed and we missed (ICML 2026, hardmax attention as a Frank-Wolfe scheme, Theorem 3.1,
# with the matrix equal to the identity). The three starting points are those of the public reproduction logbook. Claim:
# J(x) = |x|^2 / 2 of every particle after step T is at most (2 / T) d^2 above its minimum over the first hull.
def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


start = [(F(1), F(0)), (F(0), F(1)), (F(-1, 5), F(-3, 10))]
weights = (F(2, 15), F(3, 15), F(10, 15))  # the origin as a convex combination, so the minimum of J over the hull is 0
assert sum(weights) == 1 and all(sum(w * p[i] for w, p in zip(weights, start)) == 0 for i in (0, 1))
diam2 = max(dot(d, d) for d in ((p[0] - q[0], p[1] - q[1]) for p in start for q in start))

pts, first_broken = start, None
for t in range(400):
    step = F(2, t + 2)
    chosen = [min(pts, key=lambda y: dot(x, y)) for x in pts]
    pts = [tuple(x[i] + step * (s[i] - x[i]) for i in (0, 1)) for x, s in zip(pts, chosen)]
    if t == 0:  # all particles now sit on two points; everything later stays on the segment between them
        a, b = sorted(set(pts))
        cross2, len2 = (a[0] * b[1] - a[1] * b[0]) ** 2, dot((b[0] - a[0], b[1] - a[1]), (b[0] - a[0], b[1] - a[1]))
        floor = cross2 / len2 / 2  # J at the point of the line through a and b that is closest to the origin
    assert min(dot(p, p) / 2 for p in pts) >= floor > 0
    if first_broken is None and max(dot(p, p) / 2 for p in pts) > F(2, t + 1) * diam2:
        first_broken = t + 1
print(f"4. squared diameter {diam2}; after one step the particles are {[tuple(map(str, p)) for p in (a, b)]}; J >= {floor} for ever; "
      f"the bound {2 * diam2}/T is first broken at T = {first_broken}")
assert first_broken is not None and F(2 * diam2, first_broken) > 0
