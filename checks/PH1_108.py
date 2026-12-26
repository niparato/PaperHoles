from fractions import Fraction as F
from itertools import product
from math import factorial

# Rows are action pairs (L,S), (L,H), (R,S), (R,H).
t = {
    (0, 0): (F(1, 10), F(1, 10), F(4, 5)),
    (0, 1): (F(4, 5), F(1, 10), F(1, 10)),
    (1, 0): (F(1, 10), F(1, 10), F(4, 5)),
    (1, 1): (F(1, 10), F(4, 5), F(1, 10)),
}
profile = ((F(3, 4), F(1, 4)), (F(1, 3), F(2, 3)))
assert all(sum(row) == 1 and all(0 <= x <= 1 for x in row) for row in t.values())
assert all(sum(p) == 1 and all(0 <= x <= 1 for x in p) for p in profile)
assert len(t) == 4
pure = ((F(1), F(0)), (F(0), F(1)))
coalitions = (frozenset(), frozenset({0}), frozenset({1}), frozenset({0, 1}))
events = ({0}, {0, 1})
assert events[0] <= events[1]

def probability(strategies, event):
    return sum(strategies[0][a] * strategies[1][b] * sum(t[a, b][j] for j in event)
               for a, b in product(range(2), repeat=2))

def value(coalition, event):
    choices = [([profile[i]] if i in coalition else pure) for i in range(2)]
    return min(probability(p, event) for p in product(*choices))

def shapley(v, i):
    others = frozenset({0, 1}) - {i}
    return sum(F(factorial(len(j)) * factorial(1 - len(j)), factorial(2)) *
               (v[j | {i}] - v[j]) for j in (frozenset(), others))

values = [{c: value(c, e) for c in coalitions} for e in events]
expected = [(F(1,10), F(1,10), F(1,10), F(9,20)),
            (F(1,5), F(1,5), F(2,3), F(2,3))]
for v, exp in zip(values, expected):
    actual = tuple(v[c] for c in coalitions)
    assert actual == exp
    print('coalition values:', ', '.join(map(str, actual)))
contributions = [(v[coalitions[1]] - v[coalitions[0]],
                  v[coalitions[3]] - v[coalitions[2]]) for v in values]
assert contributions == [(F(0), F(7,20)), (F(0), F(0))]
degrees = [shapley(v, 0) for v in values]
assert degrees == [F(7,40), F(0)] and degrees[0] > degrees[1]
maximum = max(probability(p, events[1]) for p in product(pure, repeat=2))
assert maximum == F(9,10) and maximum < 1
print('marginal contributions:', contributions)
print('responsibilities:', *degrees, 'difference:', degrees[0] - degrees[1])
print('maximum outcome probability:', maximum)
print('transition and profile probabilities:', '1/10 4/5 3/4 1/3')
print('OK')
