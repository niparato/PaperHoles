from fractions import Fraction as F
from itertools import combinations


d = 5
M, k = 2, 1
blocks = tokens = heads = width = 1
M0 = kappa = 1
R = 2
delta = F(1, 4)
zero = (0,) * d
e5 = zero[:-1] + (1,)
attention = (zero,) * (4 * d)  # Q, K, V, O
experts = [((zero,), (0,), ((0,),) * d, bias) for bias in (e5, zero)]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def expert(params, h):
    a, b, c, f = params
    for weights, bias in ((a, b), (c, f)):
        h = tuple(max(0, dot(row, h) + v) for row, v in zip(weights, bias, strict=True))
    return h


def H(x):
    return (x, -x, 1, -1, 0)


def router(t):
    return ((1, 0, -t, 0, 0), zero)


def predict(t, x):
    h = H(x)  # zero attention leaves the residual unchanged
    scores = [dot(row, h) for row in router(t)]
    assert scores == [x-t, 0] and max(map(abs, scores)) <= 1
    i = scores.index(max(scores))
    weights = [int(j == i) for j in range(M)]
    assert min(weights) >= 0 and sum(weights) == 1 and sum(map(bool, weights)) == k
    update = expert(experts[i], h)
    out = tuple(a+b for a, b in zip(h, update))
    y = dot(e5, out)
    assert abs(y) <= R and y == int(x >= t)
    return i, y


# Affine inputs and router parameters attain coordinate extrema at endpoints.
assert 0 < delta < 1 and 1 <= k <= len(experts) == M
assert d % heads == 0 and all(not any(row) for row in attention)
for x in (0, 1):
    assert max(map(abs, H(x))) <= M0 and H(x)[-1] == 0
    tied = [dot(row, H(x)) for row in (zero, zero)]
    assert tied.index(max(tied)) == 0
    assert all(abs(v) <= kappa for row in router(x) + attention for v in row)
for a, b, c, f in experts:
    assert len(a) == len(b) == width and len(c) == len(f) == d
    assert all(not any(row) for row in a+c) and not any(b)
    assert max(map(abs, f)) <= kappa
updates = [expert(p, zero) for p in experts]  # independent of input
assert M0 + max(abs(v) for u in updates for v in u) <= R
values = [dot(e5, u) for u in updates]
diameter = max(values) - min(values)
assert diameter == 1 and diameter > 2*delta

nonexpert = sum(map(len, attention + router(0)))
per_expert = sum(map(len, a+c)) + len(b) + len(f)
count = nonexpert + blocks*k*per_expert
factor = kappa*R*M0/delta
assert count > 0 and factor > 0
print('Lemma 3.7, Definition 3.1, Theorem 3.4; Appendix H.1 p. 29 (52); Appendix E p. 23 (33)')
print('attention, router, expert:', sum(map(len, attention)), sum(map(len, router(0))), per_expert)
print(f'RHS: {count} C1 log({factor} C2) + {blocks*tokens*k} C3 log({F(M,k)}e)')

# Finite instances of the arbitrary-size packing and fixed-support test.
thresholds = [F(i, 8) for i in range(1, 8)]
patterns = set(range(M))
for t in thresholds:
    supports = {predict(t, x)[0] for x in (0, t, 1)}
    assert supports == patterns and not any(supports <= {j} for j in patterns)
    assert dot(router(t)[0], H(t)) == dot(router(t)[1], H(t))
for t, s in combinations(thresholds, 2):
    x = (t+s)/2
    gap = predict(t, x)[1] - predict(s, x)[1]
    assert gap == diameter > 2*delta
print('patterns:', len(patterns), 'distance:', diameter, 'radius:', delta)
print('OK')
