from fractions import Fraction as Q
from math import factorial
import mpmath as mp

mp.mp.dps = 35
p, alpha = 1, Q(3, 2)
mu, scatter = (0, 1), (1, 1)
prior = (Q(1, 3), Q(2, 3))
m, M = Q(1, 2), 2
assert 1 < alpha <= 2 and 0 < alpha / 2 < 1
assert min(prior) > 0 and sum(prior) == 1
assert 0 < m < M and all(m <= s <= M for s in scatter)
# Constant estimators at this distribution, for every sample size.
mu_hat, scatter_hat = (0, 1), (1, 1)
assert mu_hat == mu and scatter_hat == scatter
x = 0
D = [Q((x - u)**2, s) for u, s in zip(mu_hat, scatter_hat)]
b = (alpha + p) / 2
odds = prior[1] / prior[0]
# Raise the surrogate ratio to an even power clearing both denominators.
d = b.denominator
power = odds**d * Q(scatter_hat[0], scatter_hat[1])**(d//2) * ((1+D[1])/(1+D[0]))**(-b.numerator)
assert d % 2 == 0 and power == Q(1, 2) < 1
sur = mp.root(mp.mpf(power.numerator)/power.denominator, d)
print('Theorem 6.1, Theorem B.1 p. 12, Lemma B.2 (27) p. 13')
print('D:', *D, 'exponent:', -b, 'surrogate odds:', f'{float(sur):.6f}')

# Substitute u=t^alpha in the zeroth and second Fourier moments.
a = 1 / alpha
assert 3*a == 2
lower = sum(Q((-1)**j, factorial(j))/(a+j) for j in range(4))
# Gamma(3a) = Gamma(2) = 1.
ratio_lower = 1 - Q(1, 2)/lower
assert lower > 1 and odds * ratio_lower > 1
print('Gamma lower bound:', lower, 'true odds lower bound:', odds * ratio_lower)


def density(z):
    index = mp.mpf(str(alpha))
    return mp.quad(lambda t: mp.exp(-t**index) * mp.cos(z*t),
                   [0, 1, 4, mp.inf]) / mp.pi


f0, f1 = [density(x - u) for u in mu]
assert mp.almosteq(f0, mp.mpf(str(a))*mp.gamma(mp.mpf(str(a)))/mp.pi)
assert f0 > f1 > 0 and f1/f0 > mp.mpf(str(ratio_lower))
true = mp.mpf(str(odds))*f1/f0
assert sur < 1 < true and prior[1]*f1 - prior[0]*f0 > 0
print('true odds:', f'{float(true):.6f}')
print('log score gaps:', mp.log(sur), mp.log(true))

# Other scatter v <= 2 of the same laws, constant estimates equal to v, point y = -2/5.
y = Q(-2, 5)


def base(v):
    return (1 + y**2/v) / (1 + (y - 1)**2/v)


# base(v) = (v + y^2)/(v + (y-1)^2) increases in v because y^2 < (y-1)^2.
assert y**2 < (y - 1)**2 and base(Q(1, 2)) < base(Q(1)) < base(Q(2)) == Q(6, 11)
power = odds**d * base(Q(2))**b.numerator
sur = mp.root(mp.mpf(power.numerator)/power.denominator, d)
f0, f1 = [density(mp.mpf(-2)/5 - u) for u in mu]
true = mp.mpf(str(odds))*f1/f0
assert power < 1 and sur < 1 < true
print('scatter up to 2, x = -2/5: largest (1+D0)/(1+D1):', base(Q(2)),
      'largest surrogate odds:', f'{float(sur):.6f}', 'true odds:', f'{float(true):.6f}')
print('Not at issue: inconsistency of Gaussian QDA in Theorem 6.2')
print('OK')
