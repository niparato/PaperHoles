from fractions import Fraction as Q
from itertools import product
from math import comb, erf, sqrt
from statistics import NormalDist

print('Theorem 3.4, Assumptions 3.1 and 3.2, Remark 3.6, Theorem 3.7 (p. 4); Proposition 2.2 (p. 3); E.3 (p. 19); '
      'Lemma E.6 (p. 20), Lemma E.7 (p. 21)')
d = 5
alpha = Q(1, 2)
assert 0 < alpha <= 1
signs = list(product((-1, 1), repeat=d))
vertices = [tuple(int(i == j) for i in range(d)) for j in range(d)]
assert all(min(x) >= 0 and sum(x) == 1 for x in vertices)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def mean(values):
    return Q(sum(values), len(values))


# Linear costs: vertex means and covariances determine the full quadratic form.
costs = [[dot(x, z) for z in signs] for x in vertices]
assert all(mean(c) == 0 and max(map(abs, c)) <= 1 for c in costs)
assert [[Q(dot(a, b), len(signs)) for b in costs] for a in costs] == [list(x) for x in vertices]
center = [Q(1, d)] * d
# On the simplex x.center = center.center and ||x||^2 <= max_j ||e_j||^2.
lo = dot(center, center)
hi = max(dot(x, x) for x in vertices)
assert all(dot(x, center) == lo for x in vertices)
assert 0 < lo == Q(1, 5) and hi == 1
L = 3
assert all(dot(z, z) < L**2 for z in signs)
assert mean([abs(v)**3 for v in costs[0]]) == 1
print('variance range', lo, hi, 'L^3', L**3)

# Exhaust the empirical sign laws for small N. The bootstrap plus count
# is binomial. The piecewise linear infimum occurs at a support point.
for n in range(1, 21):
    grid = [Q(2*k-n, n) for k in range(n+1)]
    covered = 0
    for k, m in enumerate(grid):
        p = Q(k, n)
        w = [comb(n, i)*p**i*(1-p)**(n-i) for i in range(n+1)]
        assert sum(w) == 1 and dot(grid, w) == m
        var = dot([(b-m)**2 for b in grid], w)
        assert var == (1-m*m)/n <= Q(1, n)
        mad = dot([abs(b-m) for b in grid], w)
        values = [t + dot([max(b-t, 0) for b in grid], w)/alpha for t in grid]
        u = min(values)
        median = next(t for i, t in enumerate(grid) if sum(w[:i+1]) >= 1-alpha)
        assert median <= u <= values[k] == m + mad and mad**2 <= var
        if u >= 0:
            assert m >= 0 or n*m*m <= 1
        if median >= 0:
            covered += comb(n, k)
    if n == 20:
        print('Fixed vertex percentile coverage at N =', n, Q(covered, 2**n))

# The normal median gives fixed-x limiting percentile coverage.
nominal = 1-alpha
fixed = (1-erf(0))/2
assert fixed == nominal
vertex_var = mean([v*v for v in costs[0]]) - mean(costs[0])**2
threshold = max(map(abs, costs[0])) / sqrt(vertex_var)
assert threshold == 1
phi = (1+erf(threshold/sqrt(2)))/2
upper = phi**d
assert upper < nominal
# Exact certificate: exp(-t^2/2) <= 1-t^2/2+t^4/8 on [0,1], pi > 3.
integral = 1-Q(1, 6)+Q(1, 40)
assert integral**2 < 6*(Q(6, 7)-Q(1, 2))**2 and Q(6, 7)**d < nominal
print('Fixed-x limit', fixed, 'selected coverage at most (limsup)', f'{upper:.6f}')
print('Shortfall at least (rounded)', f'{nominal-upper:.6f}')

# Repair: with a unique minimizer the coverage tends to Phi(c). Here c is the average of the upper normal
# quantiles over (0, a), that is the normal density at the (1-a)-quantile divided by a.
normal = NormalDist()
for a in (Q(1, 20), Q(1, 10), Q(1, 2), Q(9, 10)):
    q = normal.inv_cdf(float(1-a))
    c = normal.pdf(q)/float(a)
    assert c > q and normal.cdf(c) > 1-a
    print('Unique minimizer, nominal level', float(1-a), 'limit of the coverage', f'{normal.cdf(c):.4f}')
print('OK')
