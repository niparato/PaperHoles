from fractions import Fraction as Q
from math import log2

print('Theorem 4.1, p. 5; (28)-(29), p. 22')
X = range(3)
p = (Q(1, 2), Q(1, 3), Q(1, 6))
assert sum(p) == 1 and min(p) > 0
exceptions = {(0, 1): Q('0.53'), (1, 2): Q('0.20'), (2, 0): Q('0.64')}
K = {(u, h): exceptions.get((u, h), Q(1, 2)) for u in X for h in X}
assert all(0 <= k <= 1 for k in K.values())
print('K exceptions:', *(f'{float(k):.2f}' for k in exceptions.values()))
q = tuple(sum(p[h] * K[u, h] for h in X) for u in X)
assert q == (Q(51, 100), Q(45, 100), Q(57, 100))
print('q:', *(f'{float(k):.2f}' for k in q))

cmi, mi = [], []
for i, F in enumerate(((0, 1, 2), (1, 2, 0))):
    assert sorted(F) == list(X)  # permutation preserves counting measure
    # Observed joint masses for Y=1 and P(U=u,H=h).
    uh = {(u, h): p[h] * (F[h] == u) for u in X for h in X}
    joint = {pair: mass * K[pair] for pair, mass in uh.items()}
    w = tuple(sum(uh[u, h] for h in X) for u in X)
    assert w == (p, (p[2], p[0], p[1]))[i]
    assert (w == p) == (i == 0)
    y = sum(joint.values())
    assert y == Q(1, 2)
    for u in X:
        assert sum(joint[u, h] for h in X) == w[u] * y
    info = 0
    for h in X:
        hy = sum(joint[u, h] for u in X)
        assert hy == p[h] * y
        for u in X:
            assert (uh[u, h] > 0) == (u == F[h])
            assert not uh[u, h] or (u, h) not in exceptions
            # Conditional independence for Y=1, hence also Y=0.
            assert joint[u, h] / p[h] == (uh[u, h] / p[h]) * (hy / p[h])
            if uh[u, h]:
                a = joint[u, h]
                for mass, label_mass in ((a, hy), (uh[u, h]-a, p[h]-hy)):
                    ratio = mass * p[h] / (uh[u, h] * label_mass)
                    assert ratio == 1
                    info += mass * log2(ratio)
    cmi.append(info)
    adjusted = sum(w[u] * q[u] for u in X)
    assert adjusted == y
    assert w[0] * q[0] != sum(joint[0, h] for h in X)
    mi.append(sum(w[u] * (q[u] * log2(q[u] / adjusted) +
                         (1-q[u]) * log2((1-q[u]) / (1-adjusted))) for u in X))
    print('F', i, 'weights', tuple(int(6*t) for t in w), '/6, CMI', cmi[i], 'MI', f'{mi[i]:.8f}')

# D(t) = 1 - binary entropy is strictly increasing in |t-1/2|.
assert all(abs(q[u] - Q(1, 2)) > abs(q[0] - Q(1, 2)) for u in (1, 2))
assert cmi[0] == max(cmi) and 0 < mi[0] < mi[1]
print('gap', f'{mi[1]-mi[0]:.8f}')
print('OK')
