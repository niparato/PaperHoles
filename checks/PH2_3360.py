from collections import Counter
from fractions import Fraction as F
from itertools import count, permutations
from math import comb, erfc, exp, isqrt, pi, sqrt

u, w, z = (1, 0, 0), (F(24, 25), F(7, 25), 0), (0, 0, 1)
Q, C, D = (u, w), (u, z, w), (w, z, u)
m, n = len(Q), len(C)
B, v, b = 2, F(6, 5), F(11, 25)
lam = (0, F(1, 2))
a = tuple(v**k for k in range(n))
assert m == 2 < n == len(D) == 3 and B > 0
assert v > 0 and b > 0 and lam[0] == 0 < lam[1]
assert a == (1, F(6, 5), F(36, 25)) and b == a[-1] - a[0]
print('a:', *a, 'b:', b, 'lambda:', *lam)
for X in (Q, C, D):
    assert len(set(X)) == len(X)
    for row in X:
        assert len(row) == 3 and all(abs(x) < B for x in row)
        assert sum(x*x for x in row) == 1
        print(*row)


def alignment(X):
    costs, errors = {}, {}
    for p in permutations(range(n)):
        i, j = p[:m]
        errors[p] = sum((x-y)**2 for k in range(m) for x, y in zip(Q[k], X[p[k]]))
        costs[p] = errors[p] + lam[1]*(b - (a[j] - a[i]))
        print(i+1, j+1, 'squared error:', errors[p], 'cost:', costs[p])
        if 1 in (i, j):
            assert errors[p] >= 2 and costs[p] >= 2
    best = min(costs, key=costs.get)
    assert len(costs) == 6 and sum(c == costs[best] for c in costs.values()) == 1
    assert best[:m] == (0, 2) and costs[best] == errors[best]
    reverse = costs[2, 0, 1]
    assert reverse >= F(11, 25)
    # Eq. (20): a zero sum of squares also gives zero sum of row norms.
    assert min(errors.values()) == 0
    s = errors[best]
    d = F(isqrt(s.numerator), isqrt(s.denominator))
    assert d*d == s
    print('distance:', d, 'Eq. (20), p. 17: 0')
    return d


near, far = alignment(C), alignment(D)
S, c = F(1, 5), F(1, 2)
assert S > 0 and 0 < c < 1 and near == 0 < c*S < S < far == F(2, 5)
print('thresholds:', c*S, S)
# Each row labels a formal ReLU summand, with multiplicity as coefficient.
# A collision event is indexed by its two formal inputs for a fixed hash draw.
query = frozenset(Counter(Q).items())
near_event, far_event = [(query, frozenset(Counter(X).items())) for X in (C, D)]
assert near_event == far_event
# For each possible collision indicator on the common input, the gap vanishes.
for outcome in (0, 1):
    indicator = {near_event: outcome}
    gap = indicator[near_event] - indicator[far_event]
    assert gap == 0
    print('F.2, p. 19: collision indicator gap:', gap)


def optima(X, weight):
    """Optimal row pairs of (4) for a constant weight, with the squared mismatch and the cost."""
    table = {}
    for i, j in permutations(range(n), m):
        error = sum((x-y)**2 for q, r in ((u, X[i]), (w, X[j])) for x, y in zip(q, r))
        table[i, j] = error, error + weight*(b - (a[j] - a[i]))
    best = min(cost for _, cost in table.values())
    return {pair: value for pair, value in table.items() if value[1] == best}


# Repair, first part: with weight 2/11 the rows (1,3) and (3,1) tie at (Q,D).
# A small rotation of the row w of D selects one of them, and the distance jumps.
weight = F(2, 11)
tie = optima(D, weight)
assert set(tie) == {(0, 2), (2, 0)} and {cost for _, cost in tie.values()} == {F(4, 25)}
print('weight:', weight, 'tie of (1,3) and (3,1) at cost', tie[0, 2][1])
for step in (F(1, 1000), -F(1, 1000)):
    t = F(1, 7) + step
    moved = ((1-t*t)/(1+t*t), 2*t/(1+t*t), 0)
    (pair, (error, _)), = optima((moved, z, u), weight).items()
    assert (pair == (2, 0) and error < (c*S)**2) if step > 0 else (pair == (0, 2) and error > S**2)
    print('step:', step, 'rows:', pair[0]+1, pair[1]+1, 'distance:', round(sqrt(error), 4))


def collision(s, r):
    """Collision probability of the hash floor((g.x+shift)/r), g Gaussian, for two points at distance s."""
    x = r/s
    return 1 - erfc(x/sqrt(2)) - 2*(1 - exp(-x*x/2))/(sqrt(2*pi)*x)


# Repair, second part: k hashes of Q and of one random increasing selection of rows separate near and far.
p1, p2 = collision(float(c*S), float(S)), collision(float(S), float(S))
k = next(k for k in count(1) if p1**k/comb(n, m) > p2**k)
assert p1 > p2
print('p1, p2:', round(p1, 3), round(p2, 3), 'k:', k, 'near at least', round(p1**k/comb(n, m), 4),
      'far at most', round(p2**k, 4))
print('OK')
