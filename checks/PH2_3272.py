from fractions import Fraction as F
from math import ceil, comb


easy, hard = F(2, 5), F(1, 20)
size, difficult = 200, 4
train, cal = 99, 100
n = train + cal
beta = alpha = tilde = F(1, 10)
delta = 0
C = F(3, 5)
assert n + 1 == size and 0 < difficult < size
assert 0 < hard < easy < 1 and 0 < beta <= tilde == alpha < 1 and 0 < C < 1
rank = ceil((cal + 1) * (1 - alpha))
assert 1 <= rank <= cal
print('Algorithm 1 and Eq. (2), p. 17; Proposition 1, p. 6')
print(size, 'total;', size - difficult, 'easy', easy, ';', difficult, 'hard', hard)
print(n, 'validation;', train, 'training;', cal, 'calibration; beta', beta, 'C', C)

# Each set of hard positions in the random ordering has equal weight.
ways = covered = hard_count = hard_covered = 0
hard_success = total_success = F(0)
max_share = 0
min_zero = cal
for test in (easy, hard):
    for h in range(difficult + 1):
        k = difficult - h - int(test == hard)
        if k < 0:
            continue
        weight = comb(train, h) * comb(cal, k)
        ways += weight
        labels = [hard] * h + [easy] * (train - h)
        share = F(h, train)
        max_share = max(max_share, share)
        assert share < beta
        r = labels[ceil(beta * train) - 1]
        assert r == easy
        q = r + delta
        residuals = sorted(q - y for y in [hard] * k + [easy] * (cal - k))
        min_zero = min(min_zero, residuals.count(0))
        correction = residuals[rank - 1]
        assert residuals[0] >= 0 and correction == 0 and delta >= correction
        assert q - correction == r
        hit = test >= r
        covered += weight * hit
        budget = 1
        while 1 - (1 - r)**budget < C:
            budget += 1
        predicted = 1 - (1 - r)**budget
        assert budget == 2 and r < C <= predicted
        success = 1 - (1 - test)**budget
        assert not hit or success >= C
        total_success += weight * success
        if test == hard:
            hard_count += weight
            hard_covered += weight * hit
            hard_success += weight * success

assert ways == comb(size, difficult)
assert min_zero == cal - difficult and min_zero >= rank
print('max training share', max_share, 'minimum zeros', min_zero, 'rank', rank, 'correction', correction)
print('budget', budget, 'predicted success', predicted)
coverage = F(covered, ways)
frequency = F(hard_count, ways)
conditional = F(hard_covered, hard_count)
assert frequency == F(difficult, size) > 0 and conditional == 0
assert coverage == 1 - frequency >= 1 - tilde
print('hard frequency', frequency, 'coverage marginal', coverage, 'vs', 1 - tilde, 'on hard', conditional)
lhs = hard_success / hard_count
rhs = C * (1 - tilde)
assert lhs < rhs <= C * coverage <= total_success / ways
print('single failure', 1 - hard, 'conditional success', lhs, 'bound', rhs, 'gap', rhs - lhs)
print('OK')
