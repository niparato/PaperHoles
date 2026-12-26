from fractions import Fraction as F
from itertools import product
from math import comb

print('Theorem 4.1 (p. 5), (15) p. 13, Appendix A.4 p. 18, Kuhn et al. Theorem 18')
ell, h = 2, 1
intervals = [(-2, -1), (1, 2)]
density = F(1, 2)
weights = [density * (b - a) for a, b in intervals]
assert min(weights) > 0 and sum(weights) == 1
assert intervals[0][1] < 0 < intervals[1][0]
p = weights[1]
assert p == F(1, 2)
gap = intervals[1][0] - intervals[0][1]
assert gap**2 == 4
print('positive mass, gap, squared cost lower bound:', p, gap, gap**2)

# On each box the joint density factors, with independent private noises.
# X = U has no parent terms. Integrate over the omitted coordinate.
projected = [0, 0]
for d in (ell, h):
    total = 0
    max_norm_sq = 0
    for box in product(intervals, repeat=d):
        mass = density**d
        for a, b in box:
            mass *= b - a
        total += mass
        max_norm_sq = max(max_norm_sq, sum(max(a*a, b*b) for a, b in box))
        if d == ell:
            projected[intervals.index(box[0])] += mass
    assert total == 1 and max_norm_sq <= 8  # alpha = 2, A = exp(8)
    assert min(F(1, d), F(1, 2)) == F(1, 2)
    print('dimension, maximum squared norm, radius exponent:', d, max_norm_sq, F(1, 2))
assert projected == weights
eta = F(1, 4)
local = 1 - eta
joint = local**2
assert 0 < eta < 1 and 0 < 1 - joint < 1
assert local == F(3, 4) and joint == F(9, 16)
print('local and joint targets:', local, joint)

# Finite instance of the necessary sign-count condition for both events.
C, m = 2, 16
N = 2*m
radius_sq = F(C*C, N)
prob = [comb(N, b)*p**b*(1-p)**(N-b) for b in range(N+1)]
assert sum(prob) == 1 and max(prob) == prob[m] == F(comb(2*m, m), 4**m)
allowed = [b for b in range(N+1) if gap**2 * abs(F(b, N)-p) <= radius_sq]
width = C*C // gap**2
assert allowed == list(range(m-width, m+width+1))
upper = (2*width+1)*prob[m]
assert sum(prob[b] for b in allowed) <= upper < F(1, 2) < joint < local
print('C, m, N, counts:', C, m, N, allowed)
print('upper bound:', upper, '<', joint, '<', local)

# Corrected exponent. The mean of the squared distance has the exponent min{2/d,1/2},
# with a factor log(1+N) for d = 4; Markov's inequality and a square root halve it.
print('Fournier and Guillin (2015), Theorem 1 with squared cost')
for d in range(1, 8):
    printed = min(F(1, d), F(1, 2))
    corrected = min(F(2, d), F(1, 2)) / 2
    assert corrected == min(F(1, d), F(1, 4))
    assert (corrected < printed) == (d <= 3)
    print('d, printed exponent, corrected exponent:', d, printed, corrected)
# A radius C/N^a needs |B-m| <= C^2 N^(1-2a)/4. For a > 1/4 these are O(N^(1-2a)) counts
# of probability O(N^(-1/2)) each, so the coverage is O(N^(1/2-2a)) and tends to 0.
for a in (F(26, 100), F(1, 3), F(1, 2)):
    coverage_exp = (1 - 2*a) - F(1, 2)
    assert a > F(1, 4) and coverage_exp < 0
    print('radius exponent, exponent of the coverage bound:', a, coverage_exp)
print('OK')
