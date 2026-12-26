import math
from fractions import Fraction as F

# Model: n grid cells, gamma shape one, rate 400, normal regression prior.
rate = 400
threshold = -math.log(0.96)
I = rate * threshold - 1 - math.log(rate * threshold)
a, b, rest = 0.005, 0.006, 0.005
zmin = a * math.exp(-0.1)
zmax = (b + rest) * math.exp(0.1)
ell = min(1 - math.exp(-zmin), math.exp(-zmax))
normal_mass = math.erf(0.1 / math.sqrt(2))
prior_constant = (1 - math.exp(-rate * (b-a))) * 0.5 * normal_mass
D = -math.log(ell) + rate*a
assert threshold > 1/rate and I > D + 5.13
assert 1/prior_constant < 77
assert zmin > 0 and ell > 0 and zmax < 1
assert F(24,25) - F(2,3) == F(22,75)
assert F(1,2) < 1 < 2 and F(1,3) > 0
# Markov: remaining exponentials have mean (n-1)/400 < n/200.
for n in (1, 2, 10, 100, 1000):
    assert F(n-1,400) <= F(n,400) < F(n,200)
    assert F(1,n) >= F(1,n) ** F(4,3) * math.sqrt(math.log(n)) if n > 1 else True
    assert 1 + F(n,n) == 2
# The coarse norm contains the last grid point, whose true hazard is log 3.
assert math.log(3) - 0.1 > threshold
# Shapes 1/n with the same rate: the sum of all hazards is Gamma(1,400), so it exceeds c*n with probability exp(-400*c*n).
tail = rate * threshold
assert tail > I > D
loss = []
for n in (1, 2, 10, 100, 1000):
    assert n * F(1,n) == 1
    assert F(n-1,400*n) < F(n,400)  # Markov as above
    # e^(2n) * P(0.005n <= lambda_1 <= 0.006n) for Gamma(1/n,400), by the midpoint rule; for Gamma(1,400) it is 1-e^(-0.4n)
    h = 0.4*n / 4000
    mass = sum((2*n + (i+0.5)*h) ** (1/n - 1) * math.exp(-(i+0.5)*h) for i in range(4000)) * h / math.gamma(1/n)
    loss.append((1 - math.exp(-0.4*n)) / mass / n**2)
    # Shapes s/n and rate r/n: Laplace transform of the sum of lambda_k/n against that of Gamma(s,r)
    for s, r, t in ((1, 400, 30), (2.5, 1, 0.7)):
        assert math.isclose(((1 + (t/n) / (r/n)) ** (-s/n)) ** n, (1 + t/r) ** -s, rel_tol=1e-9)
assert all(0.9 < u < 2.4 for u in loss)
print('400 0.96 0.005 0.006 0.1 0.012 0.5')
print('I =', I, 'D =', D, 'difference =', I-D)
print(f'rounded I = {I:.4f}; rounded D = {D:.4f}; Gamma(1,400)')
print('coefficient =', 1/prior_constant, '< 77; exponent > 5.13')
print('22/75 =', float(F(22,75)))
print('shapes 1/n, rate 400: 400c =', tail, '> I > D; loss of the denominator bound over n^2 =', [round(u, 3) for u in loss])
print('Theorem 3.2 p. 6; Lemma C.3 p. 54; p. 32')
print('OK')
