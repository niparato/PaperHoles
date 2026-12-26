from fractions import Fraction as F
from math import comb, sqrt, log, exp

pi = F(1, 2)
n = 6400
delta = F(1, 2)
alpha, beta = F(1, 8), F(7, 8)
Cg, Cl, L = F(1), F(1), F(3, 8)

def loss(t, y):
    h = max(-1, min(1, t))
    return (F(27 - h, 32) if y == 1 else F(15 + 11*h, 32))

# Clipping is 1-Lipschitz; affine slopes and endpoint values certify the assumptions.
for y in (1, -1):
    endpoints = [loss(t, y) for t in (-1, 1)]
    assert 0 <= min(endpoints) <= max(endpoints) <= Cl
    assert abs(endpoints[1] - endpoints[0]) / 2 <= L
assert max(abs(t) for t in (-1, 1)) <= Cg
assert {1, -1} == {-t for t in (1, -1)}

values = {}
for t in (1, -1):
    a = loss(t, 1)
    b = loss(t, -1)
    # Both empirical losses are constant in x, irrespective of the samples.
    u = b
    z = u - pi*b
    omega = (1-pi)*a
    risk = pi*a + (1-pi)*b
    empirical = pi*a + max(omega, z)
    values[t] = (a, z, omega, risk, empirical, b)
    print('g', t, 'A Z omega R empirical Rn-', *values[t])
assert min(v[5] for v in values.values()) >= alpha
assert max(v[0] for v in values.values()) <= beta
best = min(values, key=lambda t: values[t][3])
chosen = min(values, key=lambda t: values[t][4])
assert best == -1 and chosen == 1
assert values[chosen][0] == values[chosen][1]/(1-pi)
assert values[-1][0] != values[-1][1]/(1-pi)
excess = values[chosen][3] - values[best][3]
assert excess == F(5,16)

# Exact Rademacher complexity E|sum sigma|/n for this class.
rad = F(comb(n, n//2), 2**n)
assert rad*rad <= F(1,n)
chi = 2*pi/F(80) + F(1,80)
exponent = 2*(1-pi)**2*(alpha-beta)**2/(Cl**2*(pi*pi/n+F(1,n)))
assert exponent == 1440 and chi == F(1,40)
cprime = sqrt(log(1/float(delta))/2)*float(Cl)
rhs = 16*float(L)*float(rad) + 8*float(L)*float(rad) + 2*cprime*float(chi) + 2*float(max(pi,1-pi)*Cl)*exp(-int(exponent))
upper = F(13,80)+F(1,1441)
assert cprime < 1 and rhs < float(upper) < float(excess)
# The exponential bound follows from exp(x)>1+x for positive x.
assert 2*max(pi,1-pi)*Cl == 1
assert 16*L/F(80) + 8*L/F(80) + 2*chi <= F(13,80)
left = (1-pi)*values[-1][5] - values[-1][1]
threshold = (1-pi)*(alpha-beta)
assert left == 0 and threshold == -F(3,8) and left >= threshold
assert values[-1][1] < values[-1][2]
# Corrected bound: J = R + (1-pi)*max(0, Rp+ - Rn-); the last term becomes J(g*)-R(g*), and 2*pi in chi becomes max(1, 2*pi).
def J(t):
    return values[t][3] + (1-pi)*max(F(0), values[t][0] - values[t][5])
for t in (1, -1):
    assert J(t) == pi*values[t][0] + (1-pi)*max(values[t][0], values[t][5]) >= values[t][3]
new_term = J(best) - values[best][3]
new_chi = max(F(1), 2*pi)/F(80) + F(1,80)
new_rhs = 24*float(L)*float(rad) + 2*cprime*float(new_chi) + float(new_term)
assert new_term == F(3,8) and new_rhs > float(excess)
print('corrected last term J(g*)-R(g*) =', new_term, 'corrected bound about', new_rhs, '> excess', excess)
print('n=6400 delta=1/2 Cg=1 Cl=1 L=3/8 alpha=1/8 beta=7/8')
print('loss coefficients 27 32 15 11; values', loss(1,1), loss(1,-1), loss(-1,1), loss(-1,-1))
print('Rademacher about', float(rad), '< 1/80; chi', chi, 'Delta=e^-1440')
print('bound about', rhs, '< 13/80+1/1441 =', float(upper), '< excess', excess)
print('proof left', left, 'threshold', threshold, 'event probability 1; bound e^-1440')
print('Theorem 3.3 equation 16; Lemma 3.1 equation 12; Appendix A.1 page 20; Theorem 3.2')
print('OK')
