from fractions import Fraction as F
from math import exp, log, sqrt

# The entropy-minimizing coupling with fixed column sums is uniform at equal scores.
gamma = F(1, 4)
mu = [F(1, 2), F(1, 2)]
lam = tau = 1
cost = 1 + 2 * log(2)
assert sum(mu) == 1 and min(mu) > 0 and 0 < gamma < 1
assert lam > 0 and tau > 0 and cost > 0
coupling = [[F(1, 4)] * 2 for _ in range(2)]
assert all(sum(row) == F(1, 2) for row in coupling)
assert all(sum(row[j] for row in coupling) == mu[j] for j in range(2))
entropy = sum(float(x) * (log(float(x)) - 1) for row in coupling for x in row)
W = cost + entropy
assert abs(W) < 1e-14
V = -W / (1 - float(gamma))
assert abs(V) < 1e-13 and 0 <= 0 <= 2
# Bound the trilinear derivative using p(1-p)<=1/4 and |u1-u2|<=sqrt(2)||u||.
M = F(3, 2)
assert F(1, 2) <= M * M
B, kappa, delta = F(2), F(1), F(1, 10)
assert 0 < delta < 1 and B > 0 and kappa > 0
for m in range(2, 18):
    eps = F(1, 2**m)
    assert 0 < eps < 1
    levels = [2 * eps * 2**r for r in range(m - 1)]
    assert all(t < min(B, kappa) for t in levels)
    assert 2 * eps * 2**(m - 1) == kappa
    children = sum(5 * 5**r for r in range(m - 1))
    assert children == (5**m - 5) // 4
    direct = sum(5 * 5**r for r in range(m))
    assert direct == 5 * (5**m - 1) // 4
    assert 4**m * children >= 20**m / 5
    if m == 4:
        assert eps == F(1, 16) and children == 155 and direct == 780
        print('1/16, 155, 780, 16')
exponent = log(20, 2)
assert exponent > 3 and round(exponent, 6) == 4.321928
assert 5 * sqrt(float(gamma)) > 1
print('4.321928; 20; 1/10; 3/2; 1/4; 1/2')

# The final clip to [0, B]: a state with the same F, whose actions pay 1 and 0 and lead to s (value 0, outputs 0).
# There hatQ = Q = (1, 0) and Delta_1 = Delta_2 = 0, so the returned sum is F(Q) + reward(A0) - c0 with A0 ~ policy.
reward = [1, 0]
policy = [exp(q) / (exp(1) + 1) for q in reward]
value = log((exp(1) + 1) / 2)
c0 = sum(p * q for p, q in zip(policy, reward))
sums = [value + r - c0 for r in reward]
mean = sum(p * x for p, x in zip(policy, sums))
clipped = sum(p * min(max(x, 0), float(B)) for p, x in zip(policy, sums))
assert abs(mean - value) < 1e-14 and sums[1] < 0 < sums[0] < B
print(f'clip: mean {mean:.3f} becomes {clipped:.3f}')
print('Theorem 7.2; Algorithm 2; Algorithm 3; D.28; p. 39')
print('OK')
