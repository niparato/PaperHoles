from fractions import Fraction as Q
from itertools import product

bits = (0, 1)
cells = list(product(bits, repeat=2))
half = Q(1, 2)
r = {(x, t): half * half for x, t in cells}
o = {(x, t): half * (t == x) for x, t in cells}
S = {(1, 0)}
k = 1
lo, hi, delta = Q(1, 4), half, 1
Lpsi = mu = L = 1


def E(law, f, region=cells):
    return sum(law[x, t] * f(x, t) for x, t in region)


def potential(x, t):
    return x


def zero(z, t):
    return 0


M = (zero,)
for law in (r, o):
    assert min(law.values()) >= 0 and sum(law.values()) == 1
    for b in bits:
        assert E(law, lambda x, t: x == b) == half
        assert E(law, lambda x, t: t == b) == half
assert all(t == x for (x, t), w in o.items() if w)
assert all(potential(x, 0) == potential(x, 1) == x for x in bits)
p = E(r, lambda x, t: t == k)
assert 0 < lo < hi < 1 and delta > 0 and k in bits[1:]
for b in bits:
    propensity = r[b, k] / sum(r[b, t] for t in bits)
    assert lo <= propensity == p == half <= hi
mass = E(r, lambda x, t: 1, S)
assert mass == Q(1, 4) and E(o, lambda x, t: 1, S) == 0
print('Definition 2.2, B.6:', mass, lo, p, hi)

moments, risks = {}, {}
for m in M:
    def residual(x, t):
        return potential(x, t) - m(x, t)

    def psi(x, t, phi=lambda x: x):
        return ((t == k) - p) * (potential(x, t) - m(phi(x), t))

    mean = E(r, residual, S) / mass
    assert abs(mean) >= delta and mean == 1
    g = moments[m] = E(r, psi)
    risks[m] = E(o, lambda x, t: residual(x, t)**2)
    # Two labels suffice for the image of a bit; zero ignores the labels.
    assert Lpsi > 0
    for labels in product(bits, repeat=2):
        assert E(r, lambda x, t: psi(x, t, labels.__getitem__)) == g
    inside = E(r, psi, S)
    outside = E(r, psi, set(cells) - S)
    assert {a for a in cells if psi(*a)} == {(1, 0), (1, 1)}
    assert inside == -Q(1, 8) and outside == -inside
    rhs = abs(inside) - abs(outside)
    assert abs(g) >= rhs == 0 and g == inside + outside
    assert inside / mass < lo * (1 - hi) * delta
    print('Eq. (5), B.4, B.5:', g, mean)
    print('pp. 14, 15: contributions', inside, outside, 'lower bound', rhs)

F = tuple(m for m in M if moments[m] == 0)
assert F == M and min(mu, L) > 0
best = min(risks[m] for m in F)
for m in M:
    d2 = min(E(r, lambda x, t: (m(x, t) - f(x, t))**2) for f in F)
    excess = risks[m] - best
    assert excess >= mu * d2 == 0
    assert moments[m]**2 >= L**2 * d2
    assert excess >= Q(mu, L**2) * moments[m]**2 and excess == 0
    print('Lemma C.1 p. 20 (34)-(36):', d2, excess, moments[m])
gap = min(map(abs, moments.values()))
c0 = lo * (1 - hi) * mass * delta
assert gap == 0 < c0 == Q(1, 32)
print('Definition 3.5, Theorem 3.6 p. 6:', gap, '<', c0)
print('OK')
