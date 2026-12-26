import math
from fractions import Fraction

# A concrete member of the family, with the two unspecified theorem constants set to 1.
q = 10**8
M, T = q**2, q**3
epsilon = delta = Fraction(1, 10)
# Pairwise sup distances of the specified functions are 1. A proper cover
# therefore has M+1 elements below radius 1, and one element at radius 1.
assert T + 1 > M + 1
log_N = M + 1
L = log_N + math.log(1 / float(delta))
lam = L / float(epsilon)
threshold = lam / 2
sample_lower = 2 * math.log(T) * L / float(epsilon)**2
assert T >= sample_lower
# For a fixed state X~Bin(T,1/M), E X=q. Chernoff plus union bound.
log_failure_bound = 2 * math.log(q) + threshold * (1 + math.log(q / threshold))
assert threshold > q and log_failure_bound < math.log(float(delta))
# At the first round, on the observed state the selected f differs at its
# bad action by 1. On a fresh initial state its model error averages 1/M.
left = Fraction(1, 2)
proof_right = Fraction(1, M)
assert left > proof_right and left > epsilon
# Two attainable deterministic actions require and admit the uniform cover.
assert max(Fraction(1, 1) / Fraction(1, 2) for _ in range(2)) == 2
assert all(Fraction(0) <= x <= 1 for x in (Fraction(0), Fraction(1, 2), Fraction(1)))
for name, value in [('q', q), ('M', M), ('T', T), ('epsilon', '0.1'), ('delta', '0.1'), ('c0', 1), ('c1', 1), ('Ccov', 2), ('eps_app', 0), ('log_N', log_N), ('lambda', lam), ('sample_lower', sample_lower), ('log_failure_bound', log_failure_bound), ('regret', left), ('theorem_bound', epsilon), ('gap', left-epsilon), ('proof_lhs', left), ('proof_rhs', proof_right)]:
    print(f'{name} = {value}')
print(f'gap_decimal = {float(left - epsilon):.1f}')
# With log covering numbers, the infimum is attained at radius 0 or 1.
large_M = T**3
corrected_log_N = min(math.log(large_M + 1), T)
assert corrected_log_N < T
corrected_L = corrected_log_N + math.log(1 / delta)
corrected_lam = corrected_L / float(epsilon)
sample_factor = 2 / epsilon**2
corrected_lower = float(sample_factor) * math.log(T) * corrected_L
assert T >= corrected_lower
repeat_bound = Fraction(math.comb(T, 2), large_M)
assert repeat_bound < Fraction(1, 2*T) < delta
# At a first visit the spike has no past residual and beats every rival.
assert corrected_lam - 0 > corrected_lam / 2
regret = (T * (Fraction(1, 2) - 0)) / T
assert regret > epsilon and 1 - repeat_bound > delta
print(f'1/delta = {1/delta}, 1/epsilon = {1/epsilon}, sample_factor = {sample_factor}')
print(f'corrected: M = {large_M}, log_N = {corrected_log_N}, lambda = {corrected_lam}')
print(f'sample_lower = {corrected_lower}, repeat_bound = {repeat_bound}, regret = {regret}')
# Variation for the output policy: rewards 3/4 and 1/4, every f^j is 0 at the good action.
# At state j, Q* has objective 3*lambda/4, f^j has lambda - (1-1/4)^2*N_j, every other f^i at most lambda/4.
good, bad, spike = Fraction(3, 4), Fraction(1, 4), Fraction(1)
assert 1 + good * T > M + 1 and corrected_log_N < good * T  # sup distance 3/4: same covering numbers
ratio = (spike - good) / (spike - bad)**2
assert ratio == Fraction(4, 9)
variant_threshold = float(ratio) * lam
variant_log_failure = 2 * math.log(q) + variant_threshold * (1 + math.log(q / variant_threshold))
assert variant_threshold > q and variant_log_failure < math.log(float(delta))
assert float(ratio) * corrected_lam > 0  # at a first visit N_j = 0 is below the threshold
# f^j prefers bad in every state: 1 > 0 at state j and 1/4 > 0 elsewhere.
assert spike > 0 and bad > 0
output_gap = good - bad
assert output_gap > epsilon
print(f'variation: threshold = {ratio}*lambda, log_failure_bound = {variant_log_failure}, output policy gap = {output_gap}')
# Equation (21) averaged over the initial state, for f^j in the first example.
mean_optimism = Fraction(1, 2) * (1 - Fraction(1, M)) + Fraction(1, M)
policy_value = Fraction(1, 2) * (1 - Fraction(1, M))
assert mean_optimism - policy_value == proof_right
print(f'averaged (21): {mean_optimism} - {policy_value} = {proof_right}')
print('OK')
