from fractions import Fraction as F
from itertools import combinations
from math import comb

print('Theorem 3.3 (p. 4)')
a, b, q = F(3, 10), F(1, 10), F(3, 5)
lo, hi = -1, 1
pole = 2


def K(c):
    assert lo <= c <= hi
    return F(1, pole - c)


def target(c):
    return a + (b + q*c*c)*K(c)


# The denominator stays positive; K' = K^2 is positive and increasing.
assert pole > hi
B = K(lo), K(hi)
assert B == (F(1, 3), 1) and K(hi)**2 == 1
# K's geometric series has first term and ratio 1/pole at c=1.
r = F(1, pole)
assert 0 < r < 1 and r/(1-r) == K(hi)
assert min(a, b, q) > 0
lower, upper = a + b*B[0], a + (b + q)*B[1]
assert B[0] <= lower <= upper <= B[1] and upper == target(1)
print('target coefficients:', a, b, q, 'range bounds:', lower, upper, 'B:', *B)

d = 3
points = [tuple(int(i == j) for j in range(d)) for i in range(d)]
G = [[sum(s*t for s, t in zip(x, y)) for y in points] for x in points]
assert all(G[i][i] == 1 for i in range(d))
pairs = list(combinations(range(d), 2))
assert all(G[i][j] == 0 for i, j in pairs)
# Sum of squared norms is at most d*hi. Bound the largest pair by the mean.
threshold = F(-d*hi, 2*comb(d, 2))
assert threshold == F(-1, 2)
encoded = K(threshold)
expected = max(target(G[i][j]) for i, j in pairs)
eps = F(1, 20)
gap = encoded - expected
assert encoded == F(2, 5) and expected == F(7, 20)
assert gap >= eps > 0
print('pair bound:', threshold, 'encoded >=', encoded, 'target:', expected, 'gap >=', gap, 'epsilon:', eps)

H = [[pole - 1/target(c) for c in row] for row in G]
assert all(K(H[i][j]) == target(G[i][j]) for i in range(d) for j in range(d))
assert all(H[i][i] == 1 for i in range(d))
assert all(H[i][j] == F(-6, 7) for i, j in pairs)
row_sums = list(map(sum, H))
assert row_sums == [F(-5, 7)]*d and sum(row_sums) < 0
print('H diagonal:', H[0][0], 'off diagonal:', H[0][1], 'eigenvalue:', row_sums[0])
print('OK')
