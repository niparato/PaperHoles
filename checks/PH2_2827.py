from fractions import Fraction as F
from math import exp, log, pi, sqrt, fsum

prior = rho = alpha = F(1, 2)
mu, variance, cost, scale = 1, 2, 1, 100
atoms = {frozenset({1}): (mu, variance)}
assert 0 < prior < 1 and 0 < rho <= 1 and 0 < alpha <= 1
assert mu > 0 and variance > 0 and cost > 0
for t in (1,):
    signal = [v for s, v in atoms.items() if t in s]
    residual = [v for s, v in atoms.items() if min(s) == t]
    f = 1 if t == 1 else (1-rho)**(1+(t-2)*alpha)
    assert tuple(map(sum, zip(*signal))) == (mu, variance)
    assert tuple(map(sum, zip(*residual))) == (f*mu, f*variance)

odds = prior / (1-prior)
slope = F(2*mu, variance)
tau = slope*mu
var = slope**2 * variance
assert odds == 1 and slope == 1 and tau == 1 and var == 2*tau
print('Theorem 8 p. 13; timing pp. 10, 11; equations (13), (14)')
print('tau, variance, scale:', tau, var, scale)

# Logistic curvature p(1-p) = 1/4 - (p-1/2)^2.
curvature = prior*(1-prior)
cut = F(1, 5)
upper = curvature * cut**2 / 2
assert scale*cut**2 == 4*cost
assert scale*upper-cost == -F(1, 2)
print('cut:', float(cut), 'KL coefficient:', curvature/2)


def density(x, y):
    mean = log(odds) + (2*y-1)*tau
    return exp(-(x-mean)**2/(2*var))/sqrt(2*pi*var)


def mass(x):
    return prior*density(x, 1) + (1-prior)*density(x, 0)


def score(x, y):
    return log(2/(1+exp((1-2*y)*x)))


def kl(x):
    p = 1/(1+exp(-x))
    return p*score(x, 1) + (1-p)*score(x, 0)


def integral(fn, radius, n):
    h = 2*float(radius)/n
    return h*fsum(fn((i+0.5)*h-float(radius)) for i in range(n))


# Symmetric midpoint quadrature. At +/-16 omitted Gaussian tails
# start over ten standard deviations out; KL is bounded by log(2).
zero = scale*score(log(odds), 1)
assert zero == scale*score(log(odds), 0) == 0
for n in (8192, 32768):
    expected = integral(lambda x: mass(x)*kl(x), 16, n)
    direct = integral(lambda x: prior*density(x, 1)*score(x, 1)
                      + (1-prior)*density(x, 0)*score(x, 0), 16, n)
    assert abs(direct-expected) < 1e-12
    assert expected > 0 and scale > cost/expected
    always = scale*expected-cost
    prob = integral(mass, cut, n)
    gain = integral(lambda x: mass(x)*(zero-(scale*kl(x)-cost)), cut, n)
    assert always+gain > always > zero and gain > prob/2 > 0
    values = tuple(f'{v:.6f}' for v in (expected, prob, gain))
    if n == 8192:
        coarse = values
    else:
        assert values == coarse
print('expected score, probability, gain:', *values)
print('always, never, selective:', always, zero, always+gain)
print('OK')
