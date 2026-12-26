from fractions import Fraction as F
from itertools import product, permutations
from math import ceil

m, K, alpha = 2, 2, F(1, 3)
tau = ceil((1-alpha)*(m+1))
assert tau == m
# All label assignments and all strict orders of the independent continuous U's.
covered = 0
conditional = [[0, 0] for _ in range(m+1)]
for js in product(range(1, K+1), repeat=m+1):
    for order in permutations(range(m+1)):
        u = [F(order.index(i)+1, 4) for i in range(m+1)]
        score = lambda k, i: int(js[i] == k) + u[i]
        assert all(len({score(k, i) for i in range(m+1)}) == m+1 for k in range(1, K+1))
        ranks = [sum(score(js[i], j) <= score(js[i], i) for j in range(m)) for i in range(m)]
        effective = sorted(ranks)[tau-1]
        assert effective == 2
        threshold = sorted(score(js[m], j) for j in range(m))[effective-1]
        hit = score(js[m], m) <= threshold
        c = sum(j == js[m] for j in js[:m])
        conditional[c][0] += hit
        conditional[c][1] += 1
        covered += hit
for c, (hits, total) in enumerate(conditional):
    assert F(hits, total) == F(c, c+1)
coverage = F(covered, sum(n for _, n in conditional))
assert coverage == F(5, 12) and coverage < 1-alpha
assert 1-alpha-coverage == F(1, 4)
js = [1, 1, 2]
u = [F(1, 5), F(7, 10), F(1, 2)]
def score(k, i):
    return int(js[i] == k) + u[i]
cal = [sum(score(js[i], j) <= score(js[i], i) for j in range(m)) for i in range(m)]
aug = [sum(score(js[i], j) <= score(js[i], i) for j in range(m+1)) for i in range(m+1)]
assert cal == [1, 2] and aug == [2, 3, 3]
assert sorted(aug)[m-1] > sorted(cal)[m-1]
print('5/12 2/3 1/4 1/5 7/10 1/2 26')
print('calibration ranks', cal, 'augmented ranks', aug)
print('OK')
