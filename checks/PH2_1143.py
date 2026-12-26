from fractions import Fraction as F
from math import log, sqrt

# Integrate the uniform density over the nearest-neighbour bins.
H, n, delta = 2, 1000, F(1, 20)
step = F(1, 50)
grid = [k * step for k in range(-50, 51)]
bins = [(max(F(-1), a-step/2), min(F(1), a+step/2)) for a in grid]
p = [(hi-lo)/2 for lo, hi in bins]
assert sum(p) == 1 and all(w > 0 for w in p)
assert sum(a*w for a, w in zip(grid, p)) == 0
error = max(max(a-lo, hi-a) for a, (lo, hi) in zip(grid, bins))
assert error == F(1, 100)
# The affine endpoints give the extrema of the reward and its Lipschitz constant.
reward_values = [1-abs(x-u)/2 for x in (-1, 1) for u in (-1, 1)]
assert min(reward_values) == 0 and max(reward_values) == 1
# Under shared noise f(x,u,w)=w, the next-state difference is identically zero;
# the initial noise space has one point and f is the identity in w thereafter.
C, eta = 1, F(1, 2)
assert C > 0 and 0 < eta < 1
# For uniform X, integration gives E|X-a| = (1+a^2)/2.
e2 = sum(w*a*a for a, w in zip(grid, p))
gap = (1+e2)/4
expert_return = H  # both expert actions equal their states
algorithm_return = expert_return-gap
assert algorithm_return < expert_return
# Maximal coupling of identical trajectory laws matches; independent deployment does not.
match_actual = sum(w*w for w in p)
match_coupled = sum(p)
assert match_actual < match_coupled
bound = H*(sqrt((log(1/float(delta))+log(1/float(delta)))/n)+float(error))
assert float(gap) > bound and gap > H*error
print('step denominator', step.denominator, 'n', n, 'delta', float(delta))
print('quantization error', float(error), 'asymptotic bound', float(H*error))
print('gap', gap, '=', float(gap))
print('bound about %.5f, difference about %.5f' % (bound, float(gap)-bound))
print('actual matching probability', match_actual)
print('proof page', 30)
print('OK')
