from fractions import Fraction as F
from math import log, sqrt
from itertools import product

ns, nt, cells = 100, 200, 10**6
delta, alpha = F(1, 20), F(1, 2)
p = F('0.9999')
width = (1, F('1.5') - 1, 2 - F('1.5'))
S = (p, (1-p)/width[1], 0)
T = (p, 0, (1-p)/width[2])
for density in S, T:
    assert min(density) >= 0 and sum(w*d for w, d in zip(width, density)) == 1
inside = [min(s, t) > alpha for s, t in zip(S, T)]
assert alpha > 0 and inside == [True, False, False]
assert 0 < delta < 1 and 0 < ns < cells and nt > 0

# Store exp(class-zero logit); class-one logit is zero.
truth, selected, missed = F(10, 9), F(9), F(9, 10)
def pred(r):
    assert r > 0 and r != 1
    return int(r < 1)

assert pred(truth) == pred(selected) == 0 and pred(missed) == 1
# The binary source loss against prediction zero is log2(factor).
factors = [1 + 1/r for r in (selected, truth, missed)]
assert factors[0] < min(factors[1:])
# Check the discrepancy inequalities cell by cell for every possible pair.
for i, (s, t) in enumerate(zip(S, T)):
    options = (selected, truth, missed) if inside[i] else (truth,)
    for h, critic in product(options, repeat=2):
        err = pred(h) != pred(truth)
        dis = pred(h) != pred(critic)
        if inside[i]:
            assert t*err == s*err and t*dis == s*dis
        else:
            assert (t-s)*err == (t-s)*dis == 0 and not dis

# k distinct source cells. Every training point lies in a selected cell or a tail.
risk = []
for k in range(ns+1):
    train_options = ([selected] if k else []) + ([truth] if k < ns else [])
    assert all(pred(r) == 0 for r in train_options)
    errors = (F(k*pred(selected) + (cells-k)*pred(missed), cells),
              pred(truth), pred(truth))
    source, target = [sum(w*d*e for w,d,e in zip(width, density, errors))
                      for density in (S, T)]
    assert source == target == p*(1-F(k, cells))
    risk.append(target)

# For critic h_J all paired prediction differences vanish.
train = max(pred(r) for r in (selected, truth))
tail_dis = int(pred(truth) != pred(truth))
odd_values = {tail_dis*(F(j, nt)-F(i, ns))
              for i in range(ns+1) for j in range(nt+1)}
assert odd_values == {0} and train == 0
odd = odd_values.pop()
coef = F(ns+4*nt, 2*ns*nt)
bound = train + odd + sqrt(float(coef)*log(1/delta))
assert min(risk) == risk[ns] == F('0.99980001')
assert min(risk) - bound > 0.74 and train < min(risk)
assert sum(value > bound for value in risk) == len(risk) and 1 > delta
print('Theorem 3.7; Assumptions 3.5, 3.6; A.4 p. 15')
print('split 1.5, density', float(p), 'tail mass', float(1-p), 'alpha', alpha)
print(ns, nt, '10^6 =', cells, 'delta', float(delta), '1/delta', 1/delta)
print('odds', selected, truth, missed, 'loss factors', *factors)
print('training error, empirical ODD, expectation of source sum:', train, odd, train)
print('minimum fresh source and target risk', float(min(risk)))
print(f'bound {bound:.8f}, gap {min(risk)-bound:.8f} > 0.74, failure probability 1')
print('OK')
