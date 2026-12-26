from fractions import Fraction as F
from math import exp, isclose, log, sqrt

items = set(range(1, 8))
rounds = [(set(), set()), (set(), items), (set(), items), (items, set())]
L = len(rounds[0])
n = len(items)
t = len(rounds) - 1
eta = 1
assert eta > 0 and L == 2 and n == 7 and t == 3
assert all(len(pair) == L and all(s <= items for s in pair) for pair in rounds)
initial = [F(1, L)] * L
assert sum(initial) == 1 and not any(rounds[0])
# Equation (9) sums s^1 through s^(t-1) for w^t.
totals = [sum(map(len, history)) for history in zip(*rounds[1:t])]
assert totals == [0, 14]
raw = [exp(-eta * size) for size in totals]
weights = [x / sum(raw) for x in raw]
assert min(weights) > 0 and isclose(sum(weights), 1)
p = weights[0]
sets = rounds[t]
sizes = list(map(len, sets))
assert sizes == [7, 0]
support = [sum(w for w, s in zip(weights, sets) if i in s) for i in items]
assert all(x == p for x in support) and p > 0.99
expected = sum(max(0, 2*x - 1) for x in support)
assert isclose(expected, n * (2*p - 1))
normalized = [F(s, n) for s in sizes]
mean = sum(w*x for w, x in zip(weights, normalized))
variance = sum(w*(x - mean)**2 for w, x in zip(weights, normalized))
assert mean == p and isclose(variance, p*(1-p)) and 0 <= variance <= 1
best = min(sizes)
slack = sqrt(2 * log(L) * variance) + 2 * log(L) / 3
bound = best + slack
scaled = best + n * slack
assert best == 0 and expected > scaled > bound
assert expected <= n * mean and mean > min(normalized) + slack
mix = -log(sum(w * exp(-eta*x) for w, x in zip(weights, normalized))) / eta
upper = min(normalized) + log(L) / eta
assert mix > upper

# Uniform scores: recall loss is Bernoulli with parameter threshold.
threshold = alpha = F(1, 2)
assert 0 < threshold <= alpha < 1
probability = F(1)
for pair in rounds:
    for s in pair:
        probability *= (1 - threshold)**len(s) * threshold**(n - len(s))
assert probability > 0
print('initial weights:', initial, 'pattern probability:', probability)
print('past totals:', totals, 'weights:', weights, 'sizes:', sizes, 'variance:', variance)
print(f'(16): {expected:.8f} > {bound:.8f}')
print(f'rescaled: {scaled:.8f}, excess: {expected-scaled:.8f}')
print(f'p. 17 (xx): {mean} > 0.99 > {slack:.8f}')
assert slack < 0.99
print(f'p. 16 (xvi): {mix:.8f} > {upper:.8f}')
print('OK')
