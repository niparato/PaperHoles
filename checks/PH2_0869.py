from fractions import Fraction as F
from math import log, prod, sqrt

H = 2
states = ('G', 'B')
actions = ('a1', 'a2')
delta = F(1, 10)
pre = {'a1': F(1, 2), 'a2': F(9, 10)}
post = {'a1': F(1, 2), 'a2': F(1, 10)}
transitions = [p for law in (pre, post) for p in law.values()]
transitions += [1-p for p in transitions]
transitions += [F(1, 2)]
assert len(states) == len(actions) == H
assert 0 < delta < 1 and all(F(1, 10) <= p <= F(9, 10) for p in transitions)
rewards = (0, 1, 0)
assert all(0 <= r <= 1 for r in rewards)
assert pre['a2'] - pre['a1'] == post['a1'] - post['a2'] == F(2, 5)

# The reciprocal density: conditional probability, and ratio of the old law to the new law.
ratios = [x/y for a in actions for x, y in ((pre[a], post[a]), (1-pre[a], 1-post[a]))]
reciprocal_probability = max(1/p for p in transitions)
reciprocal_ratio = max(1/q for q in ratios)
assert reciprocal_probability == 10 and reciprocal_ratio == 9

# Check the exact learning-rate weights, including all prefix sums.
for t in range(1, 81):
    weights = [F(3, i+2) * prod((1-F(3, j+2) for j in range(i+1, t+1)), start=F(1)) for i in range(1, t+1)]
    assert sum(weights) == 1
    for n in range(1, t+1):
        assert sum(weights[:n]) == F(n*(n+1)*(n+2), t*(t+1)*(t+2))

# Before the shift the density is at most 1, so the i-th bonus is at least c*sqrt(H^3*log(|S||A|KH/delta)/i).
# Its weighted sum is at least 1 for the first 8*c^2*log(80K) samples.
log_factor = len(states)*len(actions)*H/delta
assert log_factor == 80 and H**3 == 8
for c in (0.5, 1.0, 3.0):
    for K in (10**3, 10**6, 10**9):
        iota = log(log_factor*K)
        bonus_part = 0.0
        for t in range(1, int(H**3*c*c*iota)+1):
            alpha = (H+1)/(H+t)
            bonus_part = (1-alpha)*bonus_part + alpha*c*sqrt(H**3*iota/t)
            assert bonus_part >= 1

old_fraction = F(9, 10)
old_value = pre['a2']
q_lower = old_value * old_fraction**3
lemma_left = q_lower - post['a2']
regret_rate = (1-old_fraction) * (post['a1']-post['a2'])
assert q_lower > post['a1']
assert lemma_left > 0 and regret_rate > 0
print('Theorem 4.1 p. 5; Lemma A.2 p. 14')
print('10', delta, pre['a2'], post['a2'], old_fraction)
print('largest reciprocal density', reciprocal_probability, 'as a ratio', reciprocal_ratio)
print('80', log_factor)
print('0.6561', float(q_lower), '0.5561', float(lemma_left))
print('25', regret_rate.denominator, 'regret rate', regret_rate)
print('OK')
