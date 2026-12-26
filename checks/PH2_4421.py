from decimal import Decimal, getcontext
from fractions import Fraction as F

getcontext().prec = 50


def dec(x):
    return Decimal(x.numerator) / x.denominator


# Counts in units of N; parameters in units of log(63).
d = 1
available = (1, 1, 1)
used = (1, 1, 1)
b = (0, 1, 1)
assert len(b) == len(used) == len(available) == 3
assert used[0] == available[0] and all(0 < n <= m for n, m in zip(used, available))
s = sum(used[1:])
total = used[0] + s
alpha = [F(n, s) for n in used[1:]]
assert alpha == [F(1, 2)] * 2 and sum(alpha) == 1
odds = [63**k for k in b]
p = [F(r, 1 + r) for r in odds]
L = Decimal(63).ln()
lo = 1 / (1 + Decimal(5).exp())
assert 0 < lo < 1 / Decimal(2)
for k, q in zip(b, p):
    assert -5 < k * L < 5 and lo < dec(q) < 1 - lo
    masses = (1 - q, q)
    assert min(masses) > 0 and sum(masses) == 1
    assert sum(w * (x - q) for x, w in enumerate(masses)) == 0
    J = sum(w * (x - q)**2 for x, w in enumerate(masses))
    assert J == q * (1 - q) > 0  # negative log-likelihood curvature
    if k == b[0]:
        J0 = J
assert J0 == F(1, 4)
# The pooled score per observation is the pooled mean minus p(theta).
star = sum(n * q for n, q in zip(used, p)) / total
assert lo < dec(star) < 1 - lo and star == F(79, 96)
actual = sum(dec(w) * dec(w / v).ln() for w, v in zip((1-p[0], p[0]), (1-star, star)))
assert abs(actual - dec(1 / (4 * star * (1-star))).ln() / 2) < Decimal('1e-48')
delta = sum(a * (k - b[0]) for a, k in zip(alpha, b[1:]))
t_coeff = J0 * delta**2 / d
bias = F(d, 2) * F(s, total)**2 * t_coeff
variance = F(d, 2 * total)
assert bias == F(1, 18) and variance == F(1, 6)
predicted = dec(bias) * L**2
gap = predicted - actual
assert gap > Decimal('0.68')
logit = star / (1 - star)
mean_coeff = F(sum(n * k for n, k in zip(used, b)), total)
assert logit**mean_coeff.denominator < 63**mean_coeff.numerator
print('p:', *p, 'J(0):', J0, 's/N:', s, 'alpha:', *alpha)
print('pool:', star, 'complement:', 1-star)
print('(14)-(15): variance times N:', variance, 't/log^2(63):', t_coeff, 'bias/log^2(63):', bias)
print(f'KL: {actual:.6f}, predicted: {predicted:.6f}, gap: {gap:.6f}')
print(f'(69), p. 29: log({logit}) versus {mean_coeff} log(63)')
print('OK')
