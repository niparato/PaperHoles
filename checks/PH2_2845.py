from fractions import Fraction as F
from itertools import product
from math import pi, sqrt

a, b = F(1, 3), F(11, 36)
K, delta, M2 = F(11, 12), F(11, 150), F(21, 20)
print('Lemma 1 p. 4, section 3.2, A.3.1 pp. 16, 17')
print('a b K delta M^2:', a, b, K, delta, M2)
# Independent normal signs; magnitudes are independent of both signs and T.
signs = (-1, 1)
p = {(x, y): (1 + a*x + b*y)/2 for x, y in product(signs, repeat=2)}
assert 0 < min(p.values()) <= max(p.values()) < 1
assert sum(p.values())/4 == F(1, 2)
rho = F(sum(x*y for x, y in p), 4) * (2/pi)
assert rho == 0 and abs(rho) <= delta and a+b < 1
sigma_ratio = sqrt((1-b*b*2/pi)/(1-a*a*2/pi))
assert 1 < sigma_ratio < sqrt(M2)
# Both potential outcomes and the observed outcome are identically zero.
for t in (0, 1):
    outcomes = (0, 0)
    assert t*outcomes[1] + (1-t)*outcomes[0] == outcomes[t] == 0


def moments(side=None):
    # Means in units of c; cross moment in units of c^2. Each E[X_i^2] = 1.
    means = []
    for t in (1, 0):
        w = {(x, y): (q if t else 1-q)/4 for (x, y), q in p.items()
             if side is None or x == side}
        mass = sum(w.values())
        assert mass > 0
        means.append(tuple(sum(v*s[i] for s, v in w.items())/mass for i in range(2)))
        if side is None:
            assert sum(x*y*v for (x, y), v in w.items()) == 0
    return list(zip(*means))


parent = moments()
assert parent == [(a, -a), (b, -b)]
# Bound variances and correlation using c^2 < 2/3, since pi > 3.
u = F(2, 3)
assert pi > 3 and 0 < b < a and b/a == K < 1
vmin = 1-a*a*u
assert vmin > 0 and a*b*u/vmin <= delta
assert 1+(a*a-b*b)*u/vmin < M2 and M2 >= 1
print('variance lower bound, correlation upper bound:', vmin, a*b*u/vmin)
# Left tail sign integral slopes on the two half-lines for the Pearson split.
slopes = [sum(2*p[x, y]-1 for y in signs)/2 for x in signs]
assert slopes == [-a, a]
assert slopes[0]**2 == slopes[1]**2 > 0  # factor multiplying min/max


def gap(pair):
    return pair[0]-pair[1]


def loss(pair):
    return sum(m*m for m in pair)  # denominator squared = 2 - loss*c^2


def asmd(pair):
    return abs(gap(pair))*sqrt(2/pi/(2-loss(pair)*2/pi))


P = asmd(parent[0])
assert asmd(parent[1]) < K*P
for side in signs:
    split, other = moments(side)
    assert split == (side, side) and asmd(split) == 0
    assert other == (b/(1+side*a), -b/(1-side*a))
    predicted = gap(parent[1]) + rho*sigma_ratio*(gap(split)-gap(parent[0]))
    assert predicted == float(2*b) < gap(other)
    print('p. 16 predicted and actual gaps / c:', gap(parent[1]), gap(other))
    C = abs(gap(split)-gap(parent[0]))/gap(parent[0])
    assert C == 1 and C*M2*delta < 1-K
    print('C, CM^2 delta, 1-K:', C, f'{float(C*M2*delta):.3f}', 1-K)
    print('side, X2 means / c, gap / c:', side, *other, gap(other))
    assert gap(other) == F(11, 16) > gap(parent[0])
    # Exact comparisons for all 0 < c^2 < u.
    assert loss(parent[1]) < loss(parent[0]) < loss(other) < 2/u
    print('p. 17: parent vs child denominator loss:', loss(parent[1]), loss(other))
    A = asmd(other)
    assert A > P
    print('parent, child, increase:', *(f'{z:.6f}' for z in (P, A, A-P)))

# Alternative reading: common within-group Gaussian covariance.
K = d = F(1, 100)
delta = F(99, 100)
rho = -delta
C = M = 1
assert 1-rho**2 > 0  # positive densities on all of R^2
means = [(s*K*d/2, s*d/2) for s in (1, -1)]
g1, g2 = map(gap, zip(*means))
assert 0 < g1 == K*g2 < g2 == d
assert abs(rho) <= delta and C*M*M*delta == 1-K
print('within groups: K=d, rho:', f'{float(K):.2f}', f'{float(rho):.2f}')
# At z=d/2, phi(0)>199/500, exp(-z^2/2)>1-z^2/2,
# and Phi(z) <= 1/2+z/2. Convexity extends the bound to smaller z.
z = d/2
assert F(199, 500) < 1/sqrt(2*pi) < F(1, 2)
lam_min = F(199, 500)*(1-z*z/2)/(F(1, 2)+z/2)
h = F(5, 8)
assert lam_min**2 > h
assert means[0][1]-means[1][1] == d and -means[1][1] == z
# The mean value theorem bounds the shift difference between h*d and C*d.
gap_min = g1-rho*h*d
var_max = 1-rho**2*h
ratio = gap_min/d
assert ratio == F(503, 800) and 0 < var_max < ratio**2
assert gap_min**2/(2*var_max) > g2**2/2  # child vs parent ASMD squared
assert 2*var_max < 2  # child denominator squared vs p. 17
print('m lower bound, gap bound / d, variance bound:', h, ratio, var_max)
print('OK')
