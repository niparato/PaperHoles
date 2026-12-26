from decimal import Decimal, getcontext
from fractions import Fraction as F
from itertools import product
import math

getcontext().prec = 60
I = 10**12
K, n, q = 28, 3, 1
mu, L, variance, lam = F(1), F(2), F(1, 3), F(3)
kappa = L/mu
eps, p = F(1, 10**12), F(1, 2)
a = F(I + 12, I + 14)
r = 4*a - 3
ad = Decimal(a.numerator) / Decimal(a.denominator)
rd = Decimal(r.numerator) / Decimal(r.denominator)
ai = ad**I
ri = rd**I
e = Decimal(1).exp()
sqrt3 = Decimal(3).sqrt()
D = 10 - (-10)
LD2 = L*D*D/2
lhs = ai*(D/sqrt3 + int(LD2)) + Decimal(1)/Decimal(I)
tau = 8*lhs
qmin = Decimal(2)/tau
bound = Decimal(n*K)*e**2/3 * (Decimal(2)*Decimal(10)**-12).sqrt()
# Uniform moments, smoothness, strong convexity, diameter and algorithm inputs.
assert F(1, 2)*(F(1)**2 - F(-1)**2)/2 == 0
assert F(1, 2)*(F(1)**3 - F(-1)**3)/3 == variance
assert mu <= 1 <= L and kappa == 2 and lam*mu >= 3
assert D == 20 and LD2 == 400
assert 0 < a < 1 and a == F(I+2*lam*L, I+2+2*lam*L)
assert 0 < r < 1 and ri < Decimal(1)/9
# x_t=c/4 + r^(t-1)(-9c/4-3xi_0) minus a
# geometric sum of later noises: the center coefficient is nonnegative
# at t=I+1, and the total absolute noise coefficient is at most 3/4+9r^I/4.
assert Decimal(1)/4 - Decimal(9)*ri/4 > 0
assert (Decimal(1)/4-Decimal(9)*ri/4)+(Decimal(3)/4+Decimal(9)*ri/4) == 1
radius = F(1, 4) + F(9, 4) + 3
assert radius == F(11, 2) < 10
assert ai > 1/e**2
assert q >= qmin and n*K == 84
assert K == math.ceil(math.log(1/float(eps)))
assert bound < Decimal('0.000293') < Decimal(1)/2
assert lhs > Decimal(400)/e**2 and lhs > Decimal(5)*Decimal(10)**-13
# Constants in (44).
ratios = (K/math.log(1/float(eps)),
          I/max(float(kappa)*math.log(float(kappa/eps)), float(kappa*variance/(mu*eps))),
          n/math.log(1/float(p)))
assert max(ratios) < 5
# Any J >= 4 in place of I: r^J < 1/9 exactly for J = 4, 5, and for J >= 6
# r^J = (1-8/(J+14))^J <= exp(-8J/(J+14)) <= exp(-12/5).
assert all((1 - F(8, J + 14))**J < F(1, 9) for J in (4, 5)) and math.exp(-12/5) < 1/9
# Sharp constants: f(u,v) = u^2/2 + v^2 on [-10,10]x[-1,1], no noise in v. From v = 0 the v-gradient 2v is 0,
# so v = 0 for all iterates; the squared diameter is 20^2+2^2, and (39) still allows q = 1.
v = 0
for _ in range(100):
    v = min(max(0 - lam*(2*v), -1), 1)
assert v == 0 and 18*(1 + lam*mu)*variance/(lam*L*L) < 8*L*(D*D + 2*2)/2*F(1, 9) and e**2 < 9
print('dom h = [-10, 10], diameter', D, ', L D^2/2 =', LD2)
print('alpha = (I+%d)/(I+%d), iterates within' % (2*lam*L, 2 + 2*lam*L), radius)
print('eps = 10^{%d}, I = 10^{%d}, K = %d, n*K = %d' % (round(math.log10(eps)), round(math.log10(I)), K, n*K))
print('constants in (44):', ['%.3f' % v for v in ratios])
print('alpha^I =', ai, 'r^I =', ri)
print('tau =', tau, 'q lower bound =', qmin)
up = Decimal(math.ceil(bound*10**6))/10**6
assert bound < up == Decimal('0.000293')
print('success bound =', bound, '<', up, '; required', 1 - p)
rhs = eps/kappa
assert rhs == 5*F(1, 10**13)
print('(54) left =', lhs, '> 400e^{-2} =', Decimal(400)/e**2, '; right = 5*10^{-13} =', float(rhs))


# Repair: alpha/(1-alpha) = J/(2l) + lambda L.
def repaired_call(kap, J, l, s, lo, hi, c):
    """Exact mean, over all signs of the gradient noise +-s, of
    phi^lam(w) - phi^lam(zhat) + (zhat-z)^2/(2 lam) for f' = x (x<0), kap*x (x>=0), dom h = [lo,hi],
    and the bound alpha^J (s D + kap D^2/2) + l lam s^2/J."""
    m = F(J)/(2*l) + lam*kap
    al = m/(1 + m)
    curv = lambda t: 1 if t < 0 else kap
    phi = lambda t: curv(t)*t*t/2 + (t - c)**2/(2*lam)
    clip = lambda t: min(max(t, lo), hi)
    zhat = clip(c/(1 + lam*curv(c)))
    total = F(0)
    for noise in product((-s, s), repeat=J + 1):
        x = c
        for i, u in enumerate(noise):
            g = curv(x)*x + u
            S = g if i == 0 else al*S + (1 - al)*g
            x = clip(c - lam*S)
            y = x if i == 0 else al*y + (1 - al)*x
        total += phi(y) - phi(zhat) + (zhat - x)**2/(2*lam)
    d = hi - lo
    return total/2**(J + 1), al**J*(s*d + kap*d*d/F(2)) + l*lam*s*s/J


worst = 0
for kap, l, s, box, pos in product((F(2), F(4)), (F(1), F(5, 2)), (F(1, 2), F(2)),
                                   ((F(-10), F(10)), (F(-1), F(1, 2))), (F(0), F(1, 3), F(1))):
    mean, cap = repaired_call(kap, 6, l, s, *box, box[0] + pos*(box[1] - box[0]))
    assert mean <= cap
    worst = max(worst, mean/cap)
print('repair: largest exact mean / bound =', float(worst))
# alpha^J <= exp(-l) for J >= 2l(1+lambda L), and explicit inputs for which the right side of (51)
# is at most eps in the example: 8(12+57 kappa) eps_k + D^2/(14 lambda((8/7)^K-1)).
scale, coef = D*math.sqrt(variance) + int(LD2), 8*(12 + 57*float(kappa))
l = math.log(4*coef*scale/float(eps))
J = math.ceil(max(2*l*(1 + lam*L), 4*coef*l*float(lam*variance)/float(eps)))
first = math.exp(-J/(1 + J/(2*l) + float(lam*L)))
assert first <= math.exp(-l)*(1 + 1e-9)
outer = math.ceil(math.log(1 + 2*D*D/(14*float(lam*eps)))/math.log(8/7))
right51 = coef*(first*scale + l*float(lam*variance)/J) + D*D/(14*float(lam)*((8/7)**outer - 1))
assert right51 <= float(eps)
print('repair: l = %.2f, I = %.3e, K = %d, n = %d give (51) right side %.3e <= eps'
      % (l, J, outer, math.ceil(72*math.log(2*outer/float(p))), right51))
print('OK')
