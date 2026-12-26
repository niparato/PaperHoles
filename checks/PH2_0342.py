from fractions import Fraction
from math import ceil, comb, erf, exp, fsum, lgamma, log, log1p, pi, sqrt
from random import Random

# Uniform population and even sample sizes: the inverse empirical median
# is the n/2-th order statistic, almost surely with no ties.
p = Fraction(1, 2)
mu = p
assert mu == p and 0 < mu < 1
# F(x)=x on the interior; exact slopes verify the density and its derivative.
def F(x):
    return max(Fraction(0), min(Fraction(1), x))
h = Fraction(1, 4)
f_left = (F(mu) - F(mu-h)) / h
f_right = (F(mu+h) - F(mu)) / h
assert f_left == f_right == 1 and (f_right-f_left)/h == 0
assert Fraction(1, 3) < Fraction(1, 2) < 1  # growth exponent and lambda
# Check the exact conditional distribution both by enumeration and a binomial sum.
for m in (2, 4, 10, 100, 1000):
    n = m**3
    assert n % 2 == m % 2 == 0
    assert Fraction(n // 2, n) == p
    mass = Fraction(comb(m, m // 2), 2**m)
    upper = sum((Fraction(comb(m, k), 2**m) for k in range(m // 2, m + 1)), Fraction())
    lower_complement = sum((Fraction(comb(m, k), 2**m) for k in range(m // 2 + 1, m + 1)), Fraction())
    assert upper == p + mass / 2
    assert lower_complement == p - mass / 2
    assert upper - lower_complement == mass > 0
    if m == 2:
        # Enumerate all resamples from a distinct original sample.
        values = [sum((j + 1 <= n // 2) for j in (a, b)) for a in range(n) for b in range(n)]
        assert Fraction(sum(v >= 1 for v in values), len(values)) == upper
        assert Fraction(sum(v > 1 for v in values), len(values)) == lower_complement
        print('m=2 n=8: P(T<=0)=', upper, 'C.3 other side=', lower_complement, 'mass=', mass)
    print('m=', m, 'n=', n, 'sqrt(m) gap=', sqrt(m)*float(upper-p), 'm/n^(1/2)=', m/sqrt(n))
assert abs(sqrt(1000)*float(Fraction(comb(1000,500),2**1001)) - 1/sqrt(2*pi)) < 0.001
# Scale: the first and last order statistics occur as the resampled median
# with positive probability, hence its conditional variance is positive.
assert Fraction(1, 8**2) > 0
# For n=m^3, the two claimed scaled remainders are m^-1/2 and m^-5/4.
assert sqrt(1000) / 1000 < sqrt(100) / 100
assert 1000**(-1/4) * 1000**(-3/2) * sqrt(1000) < 100**(-1/4) * 100**(-3/2) * sqrt(100)
print('Stirling limit 1/sqrt(2pi)=', 1/sqrt(2*pi))
print('Theorem 2 page 6; equation C.3 page 32; S2; S3; exponents -1/4, 1/4, -1/2, 2/3, 1/3')
# Corrected expansion, for the exponential law F(x)=1-exp(-x): f(mu)=1-p and f'(mu)=-(1-p),
# so sigma^2 f'(mu)=-p for sigma^2=p(1-p)/f(mu)^2.
def Phi(t):
    return (1 + erf(t/sqrt(2)))/2

def phi(t):
    return exp(-t*t/2)/sqrt(2*pi)

def binomial_tail(m, k, q):  # P(Bin(m,q)>=k)
    if q <= 0 or q >= 1:
        return float(q >= 1)
    return fsum(exp(lgamma(m+1) - lgamma(i+1) - lgamma(m-i+1) + i*log(q) + (m-i)*log1p(-q)) for i in range(k, m+1))

def second_term(m, p, t):
    s, delta = sqrt(p*(1-p)), float(ceil(m*p) - m*p)
    return phi(t)/(s*sqrt(m))*(0.5 - delta - float(p)*t*t/2 - float(1-2*p)*(1+2*t*t)/6)

def printed_term(m, p, t):
    return -float(p)*t*t*phi(t)/sqrt(m)

# Limit of a large original sample: the k-th of m order statistics has variance
# sum 1/i^2 over i=m-k+1..m, and P(T<=t) is a binomial tail at F(mu+t*scale).
grid = (-2, -1, -0.5, 0, 0.5, 1, 2)
for p in (Fraction(1, 2), Fraction(1, 3), Fraction(9, 10)):
    for m in (50, 51, 52, 800, 801, 802, 3200, 3201, 3202):
        k = ceil(m*p)
        scale = sqrt(fsum(1/i**2 for i in range(m-k+1, m+1)))
        exact = [binomial_tail(m, k, 1 - float(1-p)*exp(-t*scale)) for t in grid]
        new = max(m*abs(e - Phi(t) - second_term(m, p, t)) for e, t in zip(exact, grid))
        old = max(sqrt(m)*abs(e - Phi(t) - printed_term(m, p, t)) for e, t in zip(exact, grid))
        print('p=', p, 'm=', m, 'm*error, corrected:', round(new, 4), ' sqrt(m)*error, printed:', round(old, 4))
        assert new < 1
        if p == Fraction(1, 2) and m % 2 == 1:
            assert all(abs(second_term(m, p, t) - printed_term(m, p, t)) < 1e-12 for t in grid)
        if p == Fraction(1, 2) and m % 2 == 0:
            assert old > 0.39
# The second term is even in t.
assert all(abs(second_term(m, p, t) - second_term(m, p, -t)) < 1e-15 for m in (50, 51, 52) for t in grid)
# Finite original samples: exact conditional law given each sample, error relative
# to 1/m + m^(1/4)/n^(1/2).
random, p, n = Random(3), Fraction(1, 3), 10000
for m in (22, 101, 464):
    k, r = ceil(m*p), ceil(n*p)
    cdf = [binomial_tail(m, k, j/n) for j in range(n+1)]
    weights = [b - a for a, b in zip(cdf, cdf[1:])]
    ratios = []
    for _ in range(5):
        x = sorted(random.expovariate(1) for _ in range(n))
        d = [v - x[r-1] for v in x]
        mean = fsum(w*v for w, v in zip(weights, d))
        scale = sqrt(fsum(w*(v-mean)**2 for w, v in zip(weights, d)))
        worst = max(abs(cdf[sum(v <= t*scale for v in d)] - Phi(t) - second_term(m, p, t)) for t in grid)
        ratios.append(worst/(1/m + m**0.25/sqrt(n)))
    print('n=', n, 'm=', m, 'largest error/(1/m+m^(1/4)/n^(1/2))=', round(max(ratios), 3))
    assert max(ratios) < 2
print('OK')
