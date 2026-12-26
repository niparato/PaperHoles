import math
from fractions import Fraction

D = 2
L = 2**26
delta = Fraction(1, 2**20)
beta = math.sqrt(1 + float(delta))
log2 = math.log(2)

def radius(log_inverse_s):
    z = log_inverse_s / D
    return math.sqrt(D) * (2 + 2 * max(z**0.25, z**0.5))

R = radius(L + math.log(272 * beta))
C = float(delta) * R
bound = 128 * (L + math.log(2 * beta)) * max(1, 128**2 * C**2 / log2**2)
# Proof's c1*s and c2*s, where s=epsilon/(2 beta).
R1 = radius(L + math.log(34 * beta))
R2 = radius(L + math.log(544 * beta))
proof_C = float(delta) * max(R1, R2)
minus_log_Delta = proof_C * (R1 + R2)
# Equation (90) at the proof's alpha = 3/4: printed factor 8/(1-alpha^2); equation (99) has 128.
alpha = Fraction(3, 4)
core = (L + math.log(2 * beta)) * max(1, 64**2 * proof_C**2 / (log2 * float(2*alpha - 1))**2)
bound_90 = float(8 / (1 - alpha**2)) * core
bound_99 = 128 * core
# Mills' lower bound: Q(t) >= phi(t)/(t+1/t).
t = math.sqrt(2 * (L - 16))
log_tail_over_epsilon = 16 - math.log(t + 1/t) - math.log(2*math.pi)/2
log_ratio = math.log1p(float(delta))/2 - float(delta)*t*t/2
assert D == 2 and delta > 0
assert 1 <= beta and beta**2 >= 1 + float(delta) - 1e-15
assert min(2, 1) == 1 and min(1, beta) == 1
assert C < log2/32 and proof_C < log2/32
assert 1/17 + (1/16 - 1/17) == 1/16
assert log_tail_over_epsilon > math.log(305)
assert log_ratio < -92*log2
k = 2**86
assert math.log(k+1) - 92*log2 < math.log(1 - 1/305)
assert bound < k and bound_90 < k and bound_99 < k
# Repair: M bounds log(pi/nu); it grows as epsilon falls, so epsilon = exp(-22000) is the worst case.
kappa = log2 / 32
M = math.log(17/16) + kappa**2/2 + kappa * math.sqrt(2 * (22000 + math.log(8)))
assert math.exp(M) < 100
assert Fraction(1, 17) + Fraction(1, 8) < Fraction(1, 5)      # ball and deviation
rate = (1 - Fraction(1, 5)) / 100                             # chance to meet in one step
assert rate == Fraction(1, 125)
# 2*epsilon/5 + exp(-k/125) <= epsilon from k = 125*log(5/(3*epsilon)) on; rounded up, k <= 128*log(2/epsilon).
first_k_offset = 125 * math.log(5/3) + 1
assert first_k_offset < 128 * log2
print(f'R_l about {R:.4f}; C_l(R_l) about {C:.7f}; limit about {log2/32:.7f}')
print(f'U about {bound:.7e}; 2^86 = {k}')
print(f'log(pi(A)/epsilon) > {log_tail_over_epsilon:.6f} > log(305)')
print(f'log(nu(A)/pi(A)) < {log_ratio:.6f} < log(2^-92)')
print(f'proof -log(Delta) about {minus_log_Delta:.3f}; bound from (90) about {bound_90:.3e}, from (99) about {bound_99:.3e}')
print(f'repair, epsilon >= exp(-22000): exp(M) <= {math.exp(M):.3f} < 100; chance to meet in one step >= {rate}')
print(f'repair, number of steps: 125 < 128 and {first_k_offset:.3f} < 128*log(2) = {128*log2:.3f}')
print('parameters: 2^20 2^26 16 17 32 34 86 92 128 272 305 544')
print('OK')
