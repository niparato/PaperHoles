from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, log, pi, sqrt
from statistics import mean, pvariance, variance

print('Theorem 4.1, equations (5), (8)-(10)')
scale = 20
A, B = [tuple(F(i, scale) for i in row) for row in ((1, 2, 3, 19), (12, 13, 14, 20))]
O = A + B
n = 4
eps = F(1, 10)
assert len(set(O)) == len(O) == 8 and max(O) == 1 and min(O) > 0
assert 0 < eps < 1
cut = (1 - eps) * max(O)
print('epsilon, threshold:', eps, cut)
for group in A, B:
    assert F(len(group), len(O)) == F(2, n) == F(1, 2)
    assert sum(x >= cut for x in group) == 1
    print(tuple(int(x * scale) for x in group), '/', scale, mean(group), pvariance(group))

C = [a + b for a, b in product(combinations(A, 2), combinations(B, 2))]
U = list(combinations(O, n))
assert len(C) == comb(len(A), 2) * comb(len(B), 2) == 36
assert len(U) == comb(len(O), n) == 70
assert all(len(set(s).intersection(A)) == len(set(s).intersection(B)) == 2 for s in C)


def summarize(samples, expected_counts):
    size = len(samples)
    assert len(set(map(frozenset, samples))) == size
    assert all(len(set(s)) == len(s) == n for s in samples)
    assert all(F(sum(x in s for s in samples), size) == F(1, 2) for x in O)
    counts = Counter(max(s) * scale for s in samples)
    maximum = sum(k * c for k, c in counts.items()) / (scale * size)
    hit = F(sum(max(s) >= cut for s in samples), size)
    mu = mean(map(mean, samples))
    v = mean(map(pvariance, samples))
    assert mean(map(variance, samples)) == F(4, 3) * v
    levels = sorted(O)[n - 1:]
    frequencies = tuple(counts[x * scale] for x in levels)
    assert frequencies == expected_counts and sum(frequencies) == size
    print(size, 'max levels:', tuple(int(x * scale) for x in levels), 'counts:', frequencies)
    print('mean, variance, maximum, hit:', mu, v, maximum, hit)
    return mu, v, maximum, hit


mc, vc, xc, pc = summarize(C, (0, 3, 6, 9, 18))
mu, vu, xu, pu = summarize(U, (1, 4, 10, 20, 35))
assert mc == mu == mean(O) == F(21, 40)
assert vc == F(4309, 38400) > F(603, 5600) == vu
assert xc == F(109, 120) < F(321, 350) == xu
assert pc == F(3, 4) < F(11, 14) == pu
print('uniform advantages:', xu - xc, pu - pc)

# Equation (9) with the two moments compared in (8).
gamma = 0.5772156649015329
factor = (2 * gamma + log(n**4 / (4 * pi * log(n)))) / (2 * sqrt(2 * log(n)))
rhs_c = mc + factor * sqrt(vc)
rhs_u = mu + factor * sqrt(vu)
assert factor > 0 and rhs_c > rhs_u and xc < xu
print(f'(9) multiplier {factor:.5f}, predictions {rhs_c:.5f}, {rhs_u:.5f}')
print('OK')
