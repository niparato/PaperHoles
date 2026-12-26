from fractions import Fraction as Q
from itertools import product


def mean(values):
    values = list(values)
    return Q(sum(values), len(values))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


zero = (0, 0, 0)
rows = ((1, 0, 0), (0, 1, 0))
assert all(dot(w, w) <= 1 for w in (*rows, zero))


def encode(tree, w):
    root, neighbor = tree  # one neighbor, so its feature is the mean
    score = dot(w, root) + dot(zero, neighbor)
    return max(-1, min(1, score))


samples = list(product((-1, 1), repeat=3))
clean, masked, labels = [], [], []
for x, y, z in samples:
    tree = ((x, y, z), zero)
    corrupted = ((x, y, 0), zero)
    assert all(dot(v, v) <= 3 for v in tree + corrupted)
    for t, outputs in ((tree, clean), (corrupted, masked)):
        outputs.append(tuple(encode(t, w) for w in rows))
        assert outputs[-1] == (x, y)
    labels.append(y)
assert set(labels) == {-1, 1} and clean == masked
X, Y = zip(*clean)
Xm, Ym = zip(*masked)
assert set(X) == set(Y) == {-1, 1}
assert all(X.count(s) == Y.count(s) == len(samples)//2 for s in (-1, 1))


def least_squares(u, v):
    # E[(wu-v)^2] = a w^2 - 2 b w + c
    a = mean(x*x for x in u)
    b = mean(x*y for x, y in zip(u, v, strict=True))
    c = mean(y*y for y in v)
    assert a > 0
    w = max(-1, min(1, b/a))
    loss = mean((w*x-y)**2 for x, y in zip(u, v))
    assert loss == a*w*w - 2*b*w + c
    return w, loss, (a, -2*b, c)


def hinge(u):
    margins = [x*y for x, y in zip(u, labels, strict=True)]
    assert all(abs(m) <= 1 for m in margins)
    # No truncation on [-1,1], so the risk is affine in the head.
    slope = -mean(margins)
    w = 1 if slope <= 0 else -1
    loss = mean(max(0, 1-w*m) for m in margins)
    assert loss == 1 + slope*w
    return w, loss, slope


w, l, _ = least_squares(Xm, X)
wp, lp, _ = least_squares(Ym, Y)
assert w == wp == 1 and l == lp == 0
_, r, slope = hinge(X)
theta, rp, slope_p = hinge(Y)
assert slope == 0 and slope_p == -1 and theta == 1
assert r == 1 and rp == 0
assert l-lp == 0 and r-rp > 0  # any finite multiplier of sqrt(0)
print(f'Theorem 3.3 (5), D.1 p. 19, D.2 p. 22: {r-rp} <= C_delta sqrt({l-lp}) = 0 fails')

prediction = [wp*y for y in Ym]
coef, distance, polynomial = least_squares(Xm, prediction)
cp = mean((y-x)**2 for x, y in clean)
assert polynomial == (1, 0, 1) and coef == 0 and distance == 1
assert cp == 2 and l-lp != distance + cp
print(f'pp. 23, 24: {l-lp} != {distance} + {cp} = {distance+cp}')
_, fixed, _ = least_squares(Xm, labels)
_, fixed_p, _ = least_squares(Ym, labels)
assert (fixed, fixed_p) == (1, 0) and (r-rp)**2 <= fixed-fixed_p
print('OK')
