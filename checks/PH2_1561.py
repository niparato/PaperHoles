import math
from fractions import Fraction as F

# Exact algebra shared by both Gaussian experiments.
m = 16
p, n0, n1 = m, m**2, m**8
N = n0 + n1
a = F(1, 4*m)
s = 1
h = a
kl = F(n0, 2) * (2*a)**2
tv_bound = F(1, 4)
tail_sum_bound = 1 - tv_bound
assert kl == F(1, 8) and tv_bound**2 == kl/2
assert tail_sum_bound == F(3, 4)
assert s == 1 and h == abs(a) and 2*a <= 1
# Singular-value bound: sqrt(n)-sqrt(p)-sqrt(n)/4 >= sqrt(n)/2.
for n in (n0, n1):
    assert 16*p <= n
    alpha, tau = F(1, 4), F(0)
    assert alpha <= (F(1) - F(1, 4) - F(1, 4))**2
    assert 4*alpha >= 3*tau
# The same event controls the target empirical form in the cancellation direction.
# An upper singular-value bound gives covariance <= (3/2)^2 I on a
# simultaneous event of probability tending to one.
curvature_upper = F(9*n0, 4*N)
norm2 = 2
assert curvature_upper / norm2 < F(1, 100)
# For m >= 16, N >= m^8 and log(m) <= m, so
# B/a <= 4/m^(5/2) + 2/m^(1/4), which tends to zero.
logp = math.log(p)
B = math.sqrt(logp/N) + math.sqrt(float(a))*(logp/N)**0.25
upper = 4/m**2.5 + 2/m**0.25
assert B/float(a) < upper
assert math.sqrt(logp/N) > 0
# Gaussian singular value tail for both designs and both tails.
exception_bound = 4*sum(math.exp(-n/32) for n in (n0,n1))
assert exception_bound < float(tail_sum_bound)
print('m >= 16; n0=m^2; n1=m^8; N=n0+n1')
print('m=16, n0=', n0, 'n1=', n1, 'N=', N)
print('a=h=', a, 'KL=', kl, 'TV <=', tv_bound, 'tail sum >=', tail_sum_bound)
print('RSC alpha=1/4, tau=0; pooled population form=', F(n0, N), 'squared norm=', norm2)
print('empirical curvature upper=', curvature_upper, 'ratio upper=', curvature_upper/norm2)
print('B=', B, 'B/a=', B/float(a), 'bound=', upper)
print('exception bound=', exception_bound, 'lambda=', math.sqrt(logp/N))
print('Lemma 1 p. 23; Theorem 1 p. 6; psi double derivative=1')
print('OK')
