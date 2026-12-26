from math import comb, erf, sqrt
from sympy import Rational, diff, expand, symbols, rem

b, t = symbols('b t', real=True)
signs = (-1, 1)


def mean(xs):
    return sum(xs) * Rational(1, len(xs))


# Isolate the positive root; the cubic is strictly increasing.
f = t + t**3 - 1
assert diff(f, t).is_positive
lo, hi = Rational(0), Rational(1)
for _ in range(60):
    mid = (lo + hi) / 2
    if f.subs(t, mid) < 0:
        lo = mid
    else:
        hi = mid
assert 0 < lo < hi < 1 and f.subs(t, lo) < 0 < f.subs(t, hi)
print('Theorem 3.2, Assumption 3.1; A.10 (9)-(11), pp. 19-20')
print('t about', format(float(mid), '.7f'))

for k in (2, 3, 10):  # square sizes keep both outcomes rational
    n = k*k
    nodes = set(range(n))
    graph = [nodes - {i} for i in nodes]
    assert all(i not in graph[i] and len(graph[i]) == n-1 for i in nodes)
    assert graph[0] & {0, 1} == {1}
    theta_hat = theta0 = 1
    s = Rational(1, n**3)
    assert abs(theta_hat - theta0) == 0 < s
    # Conditional on either exposure, the sign is still fair. The graph
    # law has one atom and the moment ignores both graph and exposure.
    x = n
    scores = [b + x*b**3 - Rational(R, k) for R in signs]
    psi = [mean([m]*n) for m in scores]
    assert psi == scores and mean([m.subs(b, 0) for m in scores]) == 0
    pop = mean(psi)
    assert expand(pop - b*(1+n*b**2)) == 0 and (n*b**2).is_nonnegative
    D = diff(pop, b).subs(b, 0)
    assert D == 1 and diff(pop, b).is_positive
    for R, m in zip(signs, psi):
        assert [diff(m-pop, b, j) for j in range(3)] == [-Rational(R, k), 0, 0]
        assert diff(m, b, 2) == 6*n*b

    # Every tuple of indices has the same joint law, repeats included.
    affinity = [nodes.copy() for i in nodes]
    assert sum(len(nodes - a) for a in affinity) == 0
    w = [m.subs(b, 0) for m in scores]
    for scale in (Rational(1), Rational(1, n)):
        z = [scale*v for v in w]
        assert mean(z) == 0 and n**3 * mean([v**3 for v in z]) == 0
        pairs = [v*v for v in z]
        assert set(pairs) == {scale**2/n}
        assert n**4 * (mean([p*p for p in pairs]) - mean(pairs)**2) == 0
    gamma = mean([m.subs(b, 0)**2 for m in psi])
    r = gamma**Rational(1, 2)
    assert gamma == Rational(1, n) and max([gamma])/min([gamma]) == 1
    assert r == Rational(1, k) and s/r == Rational(1, k**5)
    stats, oracle = [], []
    for R, m in zip(signs, psi):
        root = R*t/k
        assert rem(m.subs(b, root), f, t) == 0
        stats.append(D*root/r)
        oracle.append(m.subs(b, 0)/r)
        residual = expand(m.subs(b, root) - m.subs(b, 0) - D*root)
        assert expand(residual - n*root**3) == 0
        assert (residual / root).simplify() == t**2
        ratio = R*residual / (s + R*root)
        assert (ratio - t**3/(s/r + t)).simplify() == 0
    assert stats == [-t, t] and oracle == [1, -1]
    mass = mean([1 if abs(v.subs(t, hi)) <= 1 else 0 for v in stats])
    normal = erf(1/sqrt(2))
    assert mass == 1 > normal
    print('n', n, 'Gamma', gamma, 's/r', s/r, 'mass', mass,
          'normal about', format(normal, '.6f'), 'gap about', format(float(mass)-normal, '.6f'))

    # Replace C1 by the oracle CLT. Group independent signs by positive count.
    law = [(Rational(2*j-n, n), Rational(comb(n, j), 2**n)) for j in range(n+1)]
    assert sum(p for y, p in law) == 1 and sum(y*p for y, p in law) == 0
    assert sum(y*y*p for y, p in law) == gamma
    y = symbols('y', real=True)
    moment = b + x*b**3 - y
    assert [diff(moment-pop, b, j) for j in range(3)] == [-y, 0, 0]
    assert moment.subs({b: -1, y: -1}) < 0 < moment.subs({b: 1, y: 1})
    scaled = expand(moment.subs(b, r*t/D)/r)
    score = -moment.subs(b, 0)/r
    g = expand(scaled + score)
    assert score == k*y and g == t+t**3 and diff(g, t).is_positive
    cutoff = g.subs(t, 1)
    assert cutoff == 2
    cdf = sum(p for v, p in law if scaled.subs({t: 1, y: v}) >= 0)
    assert cdf == sum(p for v, p in law if k*v <= cutoff)
    assert erf(float(cutoff)/sqrt(2)) > normal
    # Affinity sets {i}: (9) keeps j = k = i, and (10) keeps k = i and l = j.
    z = [Rational(-R, n) for R in signs]  # law of each W_i = m_i(0)/n
    assert n * mean([v**3 for v in z]) == 0
    assert len({v*v for v in z}) == 1  # constant squares: every covariance in (10) is zero
    assert mean([v*w for v in z for w in z]) == 0  # independent pair: (11) is zero
    print('independent signs: n', n, 'P(u <= 1)', cdf, 'normal cutoff', cutoff)
print('OK')
