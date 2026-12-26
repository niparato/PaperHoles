from fractions import Fraction as F
from math import exp, log

m, lam, alpha, delta = 20, 10, F(1, 2), F(1, 2)
pi = P = Q = (F(1, 2), F(1, 2))
# rows are hypotheses; columns are groups
loss = tuple(tuple(F(int(h != y)) for h in row) for row in ((1, 0), (0, 1)) for y in (1,))
assert loss == ((0, 1), (1, 0))
assert sum(pi) == sum(P) == sum(Q) == 1 and P == Q
assert all(0 <= x <= 1 for row in loss for x in row)
assert 0 < alpha <= 1 and 0 < delta <= 1 and lam > 0
# For rho=(t,1-t), both density ratios are at most 2 and
# KL(rho||pi)=log(2)-binary_entropy(t) <= log(2).
assert max(1 / p for p in pi) <= 1 / alpha
assert log(2) >= 0
true = [max(row) for row in loss]
true_q = sum(q*r for q, r in zip(Q, true))
empirical = max(sum(Q[h]*loss[h][a] for h in range(2)) for a in range(2))
lhs = true_q - empirical + F(1, 1000)
# Empty group completion in [0,1]: the largest exponential moment
# assigns empirical loss zero, separately for each hypothesis.
empty_prob = F(1, 2)**m
# With both groups present, each empirical loss equals its population value.
conditional_moment = exp(lam / 1000)
conditional_rhs = log(len(pi) / delta * conditional_moment) / (alpha * lam)
moment = conditional_moment * (1 + float(empty_prob) * (exp(lam)-1)/2)
rhs = log(2 / float(delta) * moment) / (float(alpha)*lam)
prob = 1 - 2*empty_prob
assert empirical == F(1, 2) and true_q == 1
assert prob > delta and float(lhs) > rhs
conditional_failure = (prob if lhs > conditional_rhs else 0) / prob
assert conditional_failure == 1 > delta
print('conditional right =', f'{conditional_rhs:.6f}', 'failure probability =', conditional_failure)
# Any fixed group distribution rho=(t,1-t) has average residual 1/2.
for t in (F(0), F(1, 3), F(1, 2), F(1)):
    rho = (t, 1-t)
    residual = sum(Q[h]*(true[h]-sum(rho[a]*loss[h][a] for a in range(2))) for h in range(2))
    assert residual == F(1, 2)
print('m =', m, 'lambda =', lam, 'epsilon denominator = 1000')
print('probability = 1-2^{-19} =', float(prob))
print('left =', float(lhs), 'right <=', f'{rhs:.10f}', 'gap >=', f'{float(lhs)-rhs:.10f}')
print('moment = exp(0.01)*(1+2^{-21}*(exp(10)-1))')
print('residual = 1/2; empirical = 1/2; true = 1')
print('OK')
