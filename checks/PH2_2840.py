from fractions import Fraction as F
from math import factorial

print('Theorem 3(i) p. 30; Eq. (25) p. 31')
D, p, prime = 1, 2, 2
b, alpha, beta = map(F, (160, 320, 640))
a0 = (1-b/alpha)*(b-3)/(2*(1+prime+beta/alpha))
beta0 = b-1
assert prime > D and 1 <= p <= 2 and b > 3
for d, (u, v, w) in enumerate([(F(15, 2), a0, beta0), (b, alpha, beta)]):
    assert 2 < u < v <= w/2 and v*(1-u/v) <= u
    print('depth', d, 'b alpha beta:', u, v, w)

nu1, nu2, rho = F(1, 2), F(1, 8), F(1, 2)
scale = F(1, 2)
assert 0 < rho < 1 and 2*rho == 1
assert scale <= nu1 and 0 < nu2 < scale/2
# 2^n > sqrt(n) at n=1 and the LHS grows faster at each step.
assert alpha/beta == F(1, 2) and rho**2 < 1 and rho**2*2 < 1
print('depth:', rho, 'to power n vs n^(-%s)' % (alpha/beta))
# A new node has one previously inserted ancestor per positive level
# above it. Dyadic midpoints have odd numerators at every depth.
mids = set()
for h in range(1, 9):
    width = rho**h
    assert scale*width <= nu1*rho**h and nu2*rho**h < scale*width/2
    for i in range(2**h):
        a = (i+F(1, 2))*width
        assert a.denominator == 2**(h+1) and a not in mids
        mids.add(a)

root = gamma = peak = F(1, 2)
assert 0 < gamma < 1 and 0 < peak < 1
leaf = {s: F(s, 2)/(1-gamma) for s in (0, 1)}
assert root not in leaf and leaf == {0: 0, 1: 1}
y0, y1 = (F(1, 2)+gamma*v for v in leaf.values())
assert 0 <= y0 < y1 <= 1
coef = F(1, 50)
qmax = F(1, 2)
qmin = qmax-coef*max(peak, 1-peak)**2
curvature = (y1-y0)*coef
assert 0 < qmin < qmax < 1 and curvature > 0
assert 2*curvature*max(peak, 1-peak) <= scale
V = y0+(y1-y0)*qmax
# Eq. (25): one visit per arm, so its p-th power averages Y^p.
lower = (1-qmin)*y0**p+qmin*y1**p
for a in mids | {0, peak, 1}:
    q = qmax-coef*(a-peak)**2
    assert qmin <= q <= qmax
    f = (1-q)*y0+q*y1
    assert f == V-curvature*(a-peak)**2 and (f == V) == (a == peak)
    assert (1-q)*y0**p+q*y1**p >= lower
print('leaf', leaf, 'returns', y0, y1, 'transition coefficient', coef, 'minimum', qmin)
print('mean curvature', curvature, 'target', V, 'Eq. (25) squared liminf bound', lower)
# Hoeffding: 2 exp(-k n eps^2) <= 2 alpha!/(k n eps^2)^alpha.
k = 2/(y1-y0)**2
zeta = F(1, 4)
C = 2*factorial(int(alpha))
assert 0 < zeta < F(1, 2) and alpha.denominator == 1 and beta == 2*alpha
assert k >= 1 and C >= 2*factorial(int(alpha))/k**alpha > 0
print('Hoeffding exponent factor', k, 'C = 2 times', alpha, 'factorial')
eps = F(1, 50)
assert lower > (V+eps)**p
# For large n the error probability exceeds 1/2 by the strong law.
# Check the threshold and bound for c=1; any fixed c only changes how large n must be.
n = int(2/eps)**int(beta0)
assert a0 > 0 and beta0 > 0 and beta0.denominator == 1
assert n**a0.numerator * eps**(beta0*a0.denominator) > 1
assert (2*eps**(-beta0))**a0.denominator < n**a0.numerator
print('epsilon', eps, 'probability -> 1 vs', f'c {1/eps}^{beta0} n^(-{a0}) -> 0')
# Repair: with 2^H <= m^(1-delta) the tree holds 2^(H+1)-2 < 2 m^(1-delta) actions. The smallest cap with
# rho^H < m^(-alpha/beta), here 4^H > m, meets this bound for delta = 1/4 and m >= 16.
for m in range(16, 5001):
    H = next(h for h in range(99) if rho**(2*h)*m < 1)
    assert 2**(4*H) <= m**3
# Hoeffding for T (mean-f)^2 > 2 log m, union over at most 2 m actions and m sample sizes: probability <= 4 m^(2-2k).
# Otherwise the squaring bias is at most 4 m^(-delta) log m, and every mean f(a) is within 1/50 of the target.
assert 2-2*k <= -8 < -a0 and curvature*max(peak, 1-peak)**2 < eps
print('upper bound on the leaves: failure probability of order', f'n^({2-2*k})', 'vs claimed', f'n^(-{a0})')
# For rho^2 >= 1/2 = 2^(-2 alpha/beta) the depth condition forces 2^H > m.
for r2 in (F(1, 2), F(2, 3), F(9, 10)):
    for m in range(1, 301):
        assert 2**next(h for h in range(999) if r2**h*m < 1) > m
print('OK')
