from fractions import Fraction as Q
from itertools import combinations
from math import ceil, lcm

print('Theorem 3.2 (p. 6), Appendix B (p. 16)')
Y = range(1, 6)
p = dict(zip(Y, (Q(n, 100) for n in (8, 60, 22, 8, 2)), strict=True))
alpha = Q(1, 10)
target = 1 - alpha
assert 0 < alpha < 1 and sum(p.values()) == 1
assert 0 < p[1] < p[2] > p[3] > p[4] > p[5] > 0
print('p:', *(f'{float(v):.2f}' for v in p.values()), 'alpha:', float(alpha))


def mass(C):
    return sum(p[y] for y in C)


def risk(C):
    return sum(p[y] * min(abs(y-c) for c in C) for y in Y)


F = {k: mass(range(1, k+1)) for k in Y}
m = next(k for k in Y if F[k] >= Q(1, 2))
assert m == 2 and F[m-1] < Q(1, 2) < F[m]
K = len(Y)
s = {y: sum((F[k] - (y <= k))**2 for k in range(1, K))/(K-1) for y in Y}
d = lcm(*(v.denominator for v in s.values()))
print('RPS numerators:', *(v*d for v in s.values()), 'denominator:', d)
t = {y: rank for rank, y in enumerate((3, 2, 4, 1, 5), 1)}
counts = dict(zip(Y, (8, 61, 22, 8, 1), strict=True))
n = sum(counts.values())
r = ceil((n+1)*target)
print('calibration:', n, tuple(counts.values()), 'rank:', r)


def interval(score):
    assert len(set(score.values())) == K
    order = sorted(Y, key=score.get)
    print('order:', order)
    i = next(i for i in Y if mass(order[:i]) >= target)
    C = sorted(y for y in Y if score[y] <= score[order[i-1]])
    sample = sorted(score[y] for y in Y for _ in range(counts[y]))
    assert 1 <= r <= n and C == [y for y in Y if score[y] <= sample[r-1]]
    assert m in C and C == list(range(C[0], C[-1]+1))
    assert mass(C) == target
    print(C, 'coverage:', float(mass(C)), 'risk:', risk(C))
    return C


A, B = interval(s), interval(t)
assert A == [1, 2, 3] and B == [2, 3, 4]
best_pair = max(map(mass, combinations(Y, 2)))
assert best_pair < target
print('max pair:', float(best_pair))
assert risk(A) == p[4]+2*p[5] > risk(B) == p[1]+p[5]
print('excess:', risk(A)-risk(B))
assert sorted(Y, key=s.get)[:2] == [2, 3]
left, right = s[1]-s[2], s[4]-s[3]
assert left > right and s[1] < s[4]
assert risk([2, 3])-risk(A) == F[1] < 1-F[3] == risk([2, 3])-risk(B)
print('increments:', float(left), float(right), 'scores:', s[1], s[4])
feasible = [list(range(i, j+1)) for i in Y for j in Y if mass(range(i, j+1)) >= target]
assert min(feasible, key=lambda C: (len(C), risk(C))) == B
print('OK')
