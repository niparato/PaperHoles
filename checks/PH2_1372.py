from fractions import Fraction as F
from math import sqrt, pi

n = 10000
B = 10**20
p = F(1, 5)
a = list(range(10000, 20000)) + [0]
b = [2*x for x in a[:-1]] + [40000]
alpha, beta = F(B, 2) + 4000, B
assert 0 < alpha <= beta and all(x >= 0 and y > 0 and y >= x for x, y in zip(a, b))
assert 0 < p < 1 and len(set(a[:-1])) == n
v = p*(1-p)
na, amin, bmax = len(set(x for x in a if x > 0)), min(x for x in a if x > 0), max(b)
mz, mw = alpha + p*sum(a), beta + p*sum(b)
vz, vw = v*sum(x*x for x in a), v*sum(y*y for y in b)
cov = v*sum(x*y for x, y in zip(a, b))
mu = mz/mw
sig2 = (mz*mz*vw + mw*mw*vz - 2*cov*mz*mw)/mw**4
assert mw > 0 and mu == F(1, 2) and sig2 > 0 and vz*vw-cov*cov > 0
assert alpha-mu*beta == 4000 and all(x-mu*y == 0 for x,y in zip(a[:-1],b[:-1]))
assert a[-1]-mu*b[-1] == -20000
cdf = p
lhs = F(1,2)-cdf
first = 0.56/sqrt(float(na*v)) * (1+bmax)/amin
second = sqrt(2/pi)*float((vw*(abs(mz)+vz)+mw*mw)/(mw**3))/sqrt(float(sig2))
bound = first + second
proof_bound = 0.56/sqrt(float(na*v))*(1+max(a))/(2*min(a[:-1])) + 0.56/sqrt(float(len(a)*v))*(1+bmax)/(2*min(b))
assert float(lhs) > bound and float(lhs) > proof_bound
print('10000 10001 9999 19999 40000 20000 4000 10 20 25 0.5600')
print('n_a, a_*, b_*, v_*:', na, amin, bmax, v)
print('mu, CDF, discrepancy:', mu, cdf, lhs)
print('sigma^2:', sig2, 'det:', vz*vw-cov*cov)
print('theorem bound: about %.7f' % bound)
print('gap: about %.7f' % (float(lhs)-bound))
alt = 0.56/sqrt(float(na*v))*(1+bmax/amin)+second
assert float(lhs) > alt
print('alternative bound: about %.7f' % alt)
print('equation (38) bound: about %.7f' % proof_bound)
# bound of Theorem 3 after dividing alpha, beta, a_i, b_i by b^* (ratio, mu and sigma stay the same)
c = F(1, bmax)
scaled = 0.56/sqrt(float(na*v))*(1+1)/float(c*amin) + sqrt(2/pi)*float(
    (c*c*vw*(c*mz+c*c*vz)+c*c*mw*mw)/(c*mw)**3)/sqrt(float(sig2))
# corrected bound for all coefficients: sqrt(2/pi) (b^*/(sigma mu_w) + sigma_w/mu_w)
corrected = sqrt(2/pi)*(bmax/sqrt(float(sig2*mw*mw)) + sqrt(float(vw))/float(mw))
assert float(lhs) < corrected < scaled
print('theorem bound after division by b^*: about %.2f' % scaled)
print('OK')
