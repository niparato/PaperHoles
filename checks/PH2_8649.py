from fractions import Fraction as F
from math import sqrt


def phi_square(t):
    # phi(t**2), t >= 0
    return 4*t**3/(1+t)**2


eps = 2
a = [F(4)] + [F('0.01')]*63
d = len(a)
threshold = F('0.397')
B, E = [], []
for r in a:
    s = (1+r)/r  # target variance
    assert r > 0 and s > 0 and 0 < eps**2 < 4*s
    # Two half kicks and a drift: x' = c*x + eps*u, u' = k*x + c*u
    h = eps/(2*s)
    c = 1-eps*h
    k = -h*(1+c)
    assert c == (1-r)/(1+r) and abs(c) < 1
    v = eps**2/(1-c*c)
    assert v == s*(1+r) == s/(1-eps**2/(4*s))
    B.append((1-v/s)**2)
    assert B[-1] == r*r
    # Twice the energy change is A*x**2 + 2*M*x*u + D*u**2.
    A = (c*c-1)/s+k*k
    M = c*eps/s+k*c
    D = eps**2/s+c*c-1
    E.append(((A*v)**2+D**2)/2+M*M*v)
    y = eps**2/s
    assert E[-1] == y**3/(16*(1-y/4)) == phi_square(r)

b, e = sum(B)/d, sum(E)/d
mid = F(1, 2)
assert 0 < e < phi_square(mid) < threshold and mid**2 < b
# x < 11 - 4 sqrt(7) by squaring the positive difference 11-x.
assert 0 < b < 11 and (11-b)**2 > 16*7
assert B[0] > 11 and all(0 < x < 11 and (11-x)**2 > 16*7 for x in B[1:])
lo, hi = F(0), mid
for _ in range(60):
    t = (lo+hi)/2
    if phi_square(t) < e:
        lo = t
    else:
        hi = t
assert phi_square(lo) < e <= phi_square(hi) and hi**2 < b
print('Theorem 4.2, Lemma 4.1, Appendix B.2 p. 16, Lemma B.1 p. 17')
print('d, a:', d, a[0], float(a[1]))
print('B, E, threshold:', b, e, float(threshold))
print('comparison:', mid**2, phi_square(mid))
print('convexity endpoint 11 - 4 sqrt(7):', 11-4*sqrt(7), 'B1:', B[0])
print('Jensen LHS, RHS: %.8f %.8f' % (phi_square(sqrt(b)), e))
print('inverse, gap: %.8f %.8f' % (hi**2, b-hi**2))
print('OK')
