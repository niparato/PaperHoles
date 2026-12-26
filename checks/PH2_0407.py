from fractions import Fraction as F
from math import cos, exp, isfinite, sqrt
from statistics import NormalDist

means = [-1, 1]
p = F(1, 2)
mean = sum(p * m for m in means)
variance_mu = sum(p * (m - mean)**2 for m in means)
fourth = sum(p * (m - mean)**4 for m in means)
tau = 3
assert mean == 0 and variance_mu == 1 and fourth == 1
assert all(abs(m) < tau for m in means)
# All domains stay selected whenever the sample centroid lies in (-2, 2).
assert all(abs(m - c) < tau for m in means for c in (-2 + 1e-6, 2 - 1e-6))
# The tail is 1 on [0,1) and 0 on [1,infinity); e exp(-t) >= 1 on the first interval.
assert exp(1 - 1) >= 1
assert sum(p for m in means if m >= 1) == F(1, 2)
var_match = 1 + variance_mu
var_target = 1
assert var_match - var_target == 1
fixed_cf = exp(-0.5) * sum(float(p) * cos(m) for m in means)
target_cf = exp(-0.5)
assert fixed_cf < target_cf
assert all(abs(m) >= 1 for m in means)
# Any number N of samples per domain: the pooled mean has variance (1 + 1/N)/K, and the
# empirical characteristic function has variance (E|Y|^2 - |E Y|^2)/K <= 1/K, where Y is the
# average of exp(i t x) over one domain.
for K, N in [(100, 1), (100, 50), (10**4, 10**4)]:
    assert (variance_mu + F(1, N)) / K <= F(2, K)
    for t in (0.5, 1, 2):
        power = 1 / N + (1 - 1 / N) * exp(-t * t)
        assert 0 <= (power - (exp(-t * t / 2) * cos(t))**2) / K <= 1 / K
print('mean:', mean, 'domain variance:', variance_mu, 'fourth moment:', fourth)
print('matched variance:', var_match, 'target variance:', var_target)
print('fixed-radius CF e^{-1/2} cos(1):', fixed_cf, 'target e^{-1/2}:', target_cf)
print('half-space mass:', p, 'tail C:', exp(1))
print('Proof: Appendix A.2, p. 14')

# Gaussian domain means, one update from zero.
mu = NormalDist(0, 2)
tau = 2
assert mu.mean == 0 and mu.variance == 4 and mu.pdf(0) > 0
assert isfinite(3 * mu.variance**2)  # fourth central moment
# Markov on exp(±mu) gives the two-sided bound C exp(-t).
C = 2 * exp(mu.variance / 2)
assert isfinite(C) and 1 - mu.cdf(1) > 0  # v = delta = 1
mass = mu.cdf(tau) - mu.cdf(-tau)
assert 0 < mass < 1
# Integrate x f(x) = -variance * f'(x) over the selection interval.
center = mu.variance * (mu.pdf(-tau) - mu.pdf(tau)) / mass
assert center == 0
second = mu.variance * (mass - tau * (mu.pdf(tau) + mu.pdf(-tau))) / mass
matched = var_target + second - center**2
assert matched > var_target
print(f'Gaussian means: matched variance {matched:.9f}')
print('OK')
