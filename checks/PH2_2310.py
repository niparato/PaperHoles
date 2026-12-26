from fractions import Fraction as F
from math import exp, log, sqrt

low, high = (F(0), F(1, 4)), (F(3, 4), F(1))
gamma, kappa = F(1, 2), F(9, 20)
lr, lp = F(1), F(0)
n, delta = 30625, exp(-1)
c0, c1 = F(1), F(1)
shift = high[0] - low[0]
assert high[1] - low[1] == shift
variance = (low[1] - low[0]) ** 2 / 12
assert variance == (high[1] - high[0]) ** 2 / 12
assert 0 < gamma < 1 and gamma * lp < 1
assert lr == (F(1) - F(0)) / (F(1) - F(0))
assert shift > kappa and shift <= 1
# The singleton constant velocity exactly realizes the translation.
assert low[0] + shift == high[0] and low[1] + shift == high[1]
complexity = F(0)  # expectation of the Rademacher average of a singleton
term = sqrt(float(c0 + c1 * shift) * sqrt(log(1 / delta) / n))
prefactor = 2 * lr * (1 + gamma) / ((1 - gamma) * (1 - gamma * lp))
claim = float(prefactor * (shift - kappa)) - float(prefactor) * term
assert abs(term - 0.1) < 1e-12 and abs(claim - 1.2) < 1e-12
# All policies choose the same unique action; their returns coincide.
mean_online = sum(high) / 2
value = gamma * mean_online / (1 - gamma)
gaps = (value - value, value - value)
reduction = gaps[0] - gaps[1]
assert reduction == 0 and claim > reduction
print('intervals: [0,1/4], [3/4,1]')
print('gamma=1/2, kappa=9/20, shift=3/4, variance=' + str(variance))
print('N=30625, delta=e^-1, complexity=0, C0=C1=1')
print('error=1/10, prefactor=' + str(prefactor) + ', bound difference=6/5')
print('actual gap reduction=0, excess=6/5')
print('OK')
