from fractions import Fraction as F
from itertools import product

n = 128
zero = (0,) * (n - 2)
e1, e2 = (1, 0) + zero, (0, 1) + zero
inputs = (e1, e2)
A = (1, 1) + zero
B = [(j, 0) + zero for j in (1, 2, 3)]
eps = F(1, 10**8)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


# Each nonzero outer product has rank one. Router logits in units of log(2).
assert len(A) == n and any(A) and all(len(b) == n and any(b) for b in B)
token = [(k, k) + zero for k in (3, 2, 1)]
sentence = [(1, F(4, 3)) + zero, A, A]
print('dimension', n, 'epsilon 10^-8')


def forward(h, hierarchical):
    pooled = h  # one token
    logits = [dot(t, h)*(dot(s, pooled) if hierarchical else 1)
              for t, s in zip(token, sentence)]
    assert all(int(x) == x for x in logits)
    exps = [2**int(x) for x in logits]
    assert exps == ([16, 4, 2] if hierarchical and h == e2 else [8, 4, 2])
    probs = [F(x, sum(exps)) for x in exps]
    assert sum(probs) == 1 and len(set(probs)) == 3
    keep = sorted(range(3), key=probs.__getitem__, reverse=True)[:2]
    assert keep == [0, 1]
    weights = [w if i in keep else 0 for i, w in enumerate(probs)]
    # Eq. (6): token scores are fixed in the expert parameters.
    groups = [tuple(dot(t, h)*dot(A, h)*x for x in b) for t, b in zip(token, B)]
    for a, b in product(groups, repeat=2):
        # Restore the common log(2) factor using integral_1^2 dx/x >= 1/2.
        assert a[0]*F(1, 2) > eps and dot(a, b) > 0
        assert dot(a, b)**2 == dot(a, a)*dot(b, b)  # cosine at its maximum
    out = tuple(sum(w*dot(A, h)*x for w, x in zip(weights, col)) for col in zip(*B))
    assert not any(out[1:])
    print(exps, weights[0], out[0])
    return weights[0], out[0], int(0 in keep)


routes = [[forward(h, mode) for h in inputs] for mode in (False, True)]
(p, u, _), (q, v, _) = routes[1]
assert routes[0] == [routes[1][0]]*2
assert (p, u, q, v) == (F(4, 7), F(8, 7), F(8, 11), F(12, 11))
y = (p*u + q*v)/(p + q)
r = p*(u-y)
assert y == F(2144, 1925) and r == -q*(v-y) == F(32, 1925)
print('target and weighted residuals', y, r, q*(v-y))


# Store sqrt(2) times the gradient, so all coordinates are rational.
def gradient(h, w, o):
    scale = w*(o-y)/r
    return tuple(scale*B[0][0]*x for x in h) + tuple(scale*dot(A, h)*x for x in e1)


def inner(g, h):
    return F(dot(g, h), 2)


scores = []
indicators = []
for mode, route in enumerate(routes):
    gs = [gradient(h, w, o) for h, (w, o, _) in zip(inputs, route)]
    assert gs[0] == e1 + e1 and gs[1] == tuple((-1)**mode*x for x in e2 + e1)
    assert all(inner(g, g) == 1 for g in gs)
    cross = inner(*gs)
    assert cross == F((-1)**mode, 2)
    score = sum(inner(g, h) for g, h in product(gs, repeat=2))/4
    mean = tuple(F(a+b, 2) for a, b in zip(*gs))
    assert score == inner(mean, mean)
    scores.append(score)
    indicators.append(F(sum(i for _, _, i in route), 2))
    print('distinct values, independent draws:', cross, score)
assert scores == [F(3, 4), F(1, 4)]
delta = scores[1] - scores[0]
assert indicators == [1, 1]
# Any common gradient factor gives the same zero RHS.
rhs = (indicators[1]**2 - indicators[0]**2)*scores[0]
assert delta == -F(1, 2) < rhs == 0
print('Eq. (10) delta:', delta, 'p. 23 (15), (16), (17) predicted:', rhs)
print('OK')
