from fractions import Fraction as F
from itertools import combinations, product
from math import exp, log, sqrt

K, N, variance = 7, 3, 1
delta = F('0.01')
mu = tuple(map(F, '2.01 1.01 1.01 1 1 0 0'.split()))
assert len(mu) == K and 0 < delta < 1 and variance > 0
edges = range(1, K)


def changes(means):
    return tuple(i for i in edges if means[i-1] != means[i])


legal = [x for m in range(N, K) for x in combinations(edges, m)
         if all(b-a >= 2 for a, b in zip(x, x[1:]))]
assert legal == [(1, 3, 5), (1, 3, 6), (1, 4, 6), (2, 4, 6)]
x = changes(mu)
m = len(x)
assert x in legal and N == m < K
outer = {x[0], x[-1]}
assert [y for y in legal if outer.issubset(y)] == [x]
gaps = [abs(mu[i-1]-mu[i]) for i in x]
assert gaps == [1, delta, 1]
print('K, N, m, delta:', K, N, m, float(delta))
print('means, changes, gaps:', tuple(map(float, mu)), x, list(map(float, gaps)))
print('legal:', legal)

# A difference of empirical means has variance 2*variance/t.
scale = 2 * (2 * variance)
c = 4 * len(edges)
union_factor = len(edges) * 2 * delta / c
# Bound sum_{t>=1} t^-2 by 1 + 1/4 + integral from 2 to infinity.
assert union_factor == delta/2 and union_factor * (1 + F(1,4) + F(1,2)) < delta
T = 512
assert log(c / delta) > 2  # derivative of log(c*t^2/delta)/t is negative
b = sqrt(scale / T * log(c*T*T / delta))
half = min(gaps[0], gaps[-1])/2
assert b < half
rate = half**2 / scale
upper = K * (T + len(outer) * exp(-T*rate)/(1-exp(-rate)))
limit = F('3584.0001')
assert upper < limit
print('threshold constants, t, b, tail exponent:', scale, c, T, f'{b:.6f}', rate)
print('expected pulls <=', upper, '<', float(limit))

S = sum(1/d**2 for d in gaps)
L = log(1/(4*delta))
top = sum(1/d**2 for d in sorted(gaps, reverse=True)[:N])
bounds = (4*variance*L*S, 8*variance*L*S, 8*variance*(1-delta)*L*top-log(2)*S)
print('S =', S)
for theorem, bound in zip(('5.2 (13)', '5.4', '5.5 (18)'), bounds):
    assert bound > limit
    print(theorem, f'{bound:.2f}')

# F shifts the middle change; G and H equalize the adjacent means.
i = x[1]
left, right = mu[i-1:i+1]
for level in (right, left, (left+right)/2):
    alt = changes(mu[:i-1] + (level, level) + mu[i+1:])
    assert alt not in legal
    assert len(alt) >= N and i not in alt  # allowed once adjacent changes are included
    print('alternative:', alt)
print('Appendices F, G, H: pp. 22, 23, 24; information bound (12)')


# Repair. gap = 2 is the printed separation; gap = 1 also allows adjacent changes.
def spaced(s, gap=2):
    return all(q-p >= gap for p, q in zip(s, s[1:]))


def stuck(k, s, gap):
    """Changes of s that cannot move to another position while the others stay."""
    return [j for j in s if not any(spaced(sorted(set(s) - {j} | {p}), gap)
                                    for p in range(1, k) if p not in s)]


for n in range(1, 5):
    for k in range(max(3, 2*n), 3*n+4):
        for s in filter(spaced, combinations(range(1, k), n)):
            assert not stuck(k, s, 1) and (k < 3*n or not stuck(k, s, 2))
assert stuck(K, x, 2) and not stuck(K, x, 1)

# Merge the blocks beside each change at the best mean; Y holds the pulls per block.
means = [mu[0]] + [mu[i] for i in x]
for Y in product(range(1, 8), repeat=N+1):
    costs = []
    for d, p, q, y, z in zip(gaps, means, means[1:], Y, Y[1:]):
        best = (y*p + z*q) / (y+z)
        cost = (y*(p-best)**2 + z*(q-best)**2) / (2*variance)
        assert cost == d**2*y*z / (2*variance*(y+z)) <= d**2*(y+z) / (8*variance)
        costs.append(cost)
    assert 4*variance*S * min(costs) <= sum(Y)  # with (21): L <= min(costs), so (13)
print('repair, separated sets with N <= 4 and 3 <= K <= 3N+3:')
print('every change can move if K >= 3N, or if adjacent changes are allowed')
print('stuck in the example with the printed separation:', stuck(K, x, 2))
print('merged blocks: their cost and (21), p. 14, give (13)')
print('OK')
