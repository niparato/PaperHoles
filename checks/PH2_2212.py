from fractions import Fraction as F
from math import exp

# Uniform law on signed coordinate vectors, evaluated from its support.
d, n = 1000, 100
support = [(j, sign) for j in range(d) for sign in (-1, 1)]
p = F(1, len(support))
mean = [sum((p * sign for j, sign in support if j == k), F()) for k in range(d)]
diag = [sum((p * sign * sign for j, sign in support if j == k), F()) - mean[k]**2 for k in range(d)]
# Each sample has just one nonzero coordinate, so all off-diagonal moments vanish.
assert all(x == 0 for x in mean) and len(set(diag)) == 1
variance = diag[0]
B = max(abs(sign) for _, sign in support)
assert B == 1 and variance == F(1, d)
assert all(sum(1 for j, _ in support if j == k) == 2 for k in range(d))

# Q = n^-2(n + 2 sum_{i<j} <Y_i,Y_j>).
# Distinct pair inner products are uncorrelated, even when one index is shared.
inner_second = sum((x*x for x in diag), F())
eq = F(1, n)
vq = F(2*(n-1), n**3) * inner_second
epsilon = F(9, 100)
gap = eq - epsilon**2
assert gap > 0
lower = 1 - vq / gap**2
exponent = -F(n)*epsilon**2 / (2*(variance + F(2, 3)*B*epsilon))
upper = 2*exp(float(exponent))
assert 0 < upper < float(lower) < 1
# Step 3 uses the same variables as the example, with t=n*epsilon and M=2B.
t, V, M = n*epsilon, n*variance, 2*B
proof_bound = 2*exp(-float(t*t/(2*(V+M*t/3))))
assert abs(proof_bound-upper) < 1e-15 and float(lower) > proof_bound
for name, value in [('dimension', d), ('n', n), ('epsilon', float(epsilon)), ('sigma2', float(variance)), ('EQ', float(eq)), ('variance Q', float(vq)), ('epsilon squared', float(epsilon**2)), ('gap', float(gap)), ('lower', lower), ('lower rounded', f'{float(lower):.9f}'), ('upper rounded', f'{upper:.9f}'), ('exponent', exponent), ('t', t), ('V', float(V)), ('M', M), ('ratio', float(lower)/upper), ('ratio integer lower bound', int(float(lower)/upper)), ('trace', d*variance), ('proof page', 23), ('statement page', 4)]:
    print(name, value)
print('OK')
