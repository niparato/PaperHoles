from fractions import Fraction as F
from math import ceil, erfc, factorial, log, log1p, pi, sqrt

N, T, rho = 8192, 1, F(1, 10)
D = range(N + 1)
source = range(1, N + 1)
zvar, a = F(1, 2), F(1, 10**6)
s0 = s = 1  # variances of independent source and target noises
assert T >= 1 and 0 < rho < 1 and min(s0, s) > 0
assert len(set(source)) == N and set(source) <= set(D)
print('N, T, rho, a:', N, T, rho, a, '= 10^-6')

# Independent centered coordinates Z,H: each kernel is a positive
# multiple of an outer product. Check bounds on all pairs via diagonals.
g = [int(x == 0) for x in D]
d = [1 for x in D]
assert zvar > 0 and a > 0 and any(g) and any(d)
kg = [zvar * u**2 for u in g]
kd = [a * u**2 for u in d]
tau2 = max(kd)
assert max(kg) == zvar and tau2 == a and max(kg) + tau2 < 1

# Scalar Gaussian conditioning: precision adds for each noisy observation.
precision = 1 / zvar
mean_weights = []
ratios = F(0)
log_sum = 0
for i in source:
    u = g[i]**2 / precision
    ratios += u / (s0 + u)
    log_sum += log1p(u / s0)
    mean_weights.append(F(g[i], s0))
    precision += F(g[i]**2, s0)
assert not any(mean_weights)  # posterior mean zero for every data vector
v = [b**2 / precision for b in g]
assert v == kg and all(v[i] == 0 for i in source)
beta = 2 * log(len(D) * T**2 * pi**2 / (6 * rho))
assert beta > 0
score2 = [beta * (w + (w + s)) for w in v]
x1 = max(D, key=score2.__getitem__)
assert x1 == 0 and score2.count(score2[x1]) == 1
# Coefficients of (Z,H) in all possible differences f(x)-f(x1).
gaps = {(g[x] - g[x1], d[x] - d[x1]) for x in D}
assert gaps == {(0, 0), (-1, 0)}
print('v(0), x1, gaps:', v[0], x1, gaps)

# det(I + K/noise) = 1 + trace(K)/noise for a rank-one kernel.
det = 1 + sum(sorted(kg, reverse=True)[:N]) / s0
det_repeat = 1 + N * max(kg) / s0
assert det == F(3, 2) and det <= det_repeat
G, repeat = log(det) / 2, log(det_repeat) / 2
L = log1p(tau2 / s) / 2
C2 = float(tau2 / s) / log1p(tau2 / s)
assert 0 < L <= a / 2 and 0 < C2 <= 1 + a < 2
print('det, G, repeated G, L, C2, beta:', det, G, repeat, L, C2, beta)

# Certify the stated log bounds using pi^2 < 10 and positive
# partial sums of exp. For C2 and L use x/(1+x) <= log(1+x) <= x.
def exp_lower(x):
    return sum(F(x**k, factorial(k)) for k in range(21))


gcap, bcap = ceil(repeat), 26
assert det_repeat < exp_lower(2 * gcap)
assert len(D) * T**2 * 10 / (6 * rho) < exp_lower(F(bcap, 2))
floor_den = N - 2 * gcap
assert floor_den > 0


def bound2(b, gain, product):
    q = gain * s0 / (N - 2 * gain)
    return 8 * T * b * (T * q + product * (2 * q + s))


upper = bound2(bcap, F(gcap), 2 * a / 2)
threshold = F(1, 2)
assert 0 < bound2(beta, G, C2 * L) <= bound2(beta, repeat, C2 * L) < upper < threshold**2
print('G and beta caps, denominator floor:', gcap, bcap, floor_den)
print('B^2:', bound2(beta, G, C2 * L), '<', upper, '<', threshold**2)

# The density maximum is 1/sqrt(pi); sqrt(pi) > 3/2 since pi > 3.
assert 2 * zvar == 1 and F(3, 2)**2 < 3 < pi
p = erfc(float(threshold) / sqrt(2 * zvar)) / 2
lower = F(1, 2) - threshold / F(3, 2)
assert p >= 0.5 - threshold / sqrt(pi) > lower > rho
print('failure probability at least', p, '>', lower, '>', rho)

lhs = N * v[x1] / (s0 + v[x1])
assert ratios == log_sum == 0 and ratios <= log_sum <= 2 * G
assert lhs > 2 * gcap > 2 * repeat >= 2 * G
assert v[x1] <= T * max(v)
print('Lemma 4, pp. 15-16, (11):', ratios, log_sum)
print('fixed point:', lhs, '>', 2 * gcap, '>', 2 * G)
print('OK')
