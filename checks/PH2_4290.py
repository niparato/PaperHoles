from itertools import product
from sympy import (Matrix, Poly, Rational, S, diff, erf, exp, expand, integrate, limit, log, oo,
                   simplify, sqrt, symbols, tanh)


def H4(z):
    return z**4 - 6*z**2 + 3


def phi(z):
    return (5 - H4(z)) * Rational(1, 7)


X, Y, r = symbols('X Y r')


# Pair the first factor with each possible partner (Gaussian moment formula).
def moment(i, j):
    if i == 0:
        return (j-1)*moment(0, j-2) if j >= 2 else int(j == 0)
    same = (i-1)*moment(i-2, j) if i >= 2 else 0
    return same + (j*r*moment(i-1, j-1) if j else 0)


def gaussian(f):
    return expand(sum(c*moment(i, j) for (i, j), c in Poly(f, X, Y).terms()))


assert gaussian(H4(X)) == 0
assert gaussian(H4(X)*H4(Y)) == 24*r**4
k = gaussian(phi(X)*phi(Y))
assert k == (25 + 24*r**4)/49
assert k.subs(r, 1) == gaussian(phi(X)**2) == 1
slope = diff(k, r).subs(r, 1)
assert slope == Rational(96, 49) and slope > 1
constant = k.subs(r, 0)
print(f'kappa = ({constant.p}+{k.coeff(r, 4)*constant.q}r^4)/{constant.q}; slope at 1 = {slope}')

# Only the first two coordinates of any row can contribute.
d = symbols('d', positive=True, integer=True)
x, y = sqrt(d)*Matrix([1, 0]), sqrt(d)*Matrix([0, 1])
assert x.dot(x)/d == y.dot(y)/d == 1
rho0 = x.dot(y)/d
assert -1 < rho0 < 1 and rho0 == 0
law = {-1: Rational(1, 2), 1: Rational(1, 2)}
assert sum(law.values()) == 1
assert sum(w*p for w, p in law.items()) == 0
assert sum(w*w*p for w, p in law.items()) == 1
actual = fourth = 0
for u, v in product(law, repeat=2):
    p = law[u]*law[v]
    row = Matrix([u, v])
    a, b = row.dot(x)/sqrt(d), row.dot(y)/sqrt(d)
    assert (a, b) == (u, v)
    assert H4(a) == H4(b) == -2
    assert phi(a) == phi(b) == 1
    actual += p*phi(a)*phi(b)
    fourth += p*a**4
assert fourth == 1 and gaussian(X**4) == 3
print('Proof (p. 12): fourth moments', fourth, gaussian(X**4))
predicted = k.subs(r, rho0)
assert predicted == Rational(25, 49) and predicted > 0
assert actual == 1 and actual - predicted == Rational(24, 49)
print('actual, predicted, gap:', actual, predicted, actual - predicted)

# Repair: the activations of Table S.1 for t >= 0 and for t <= 0 (SeLU with its two positive constants).
# Each is continuous. If |phi(t)|/(1+|t|) has finite limits at both ends, then |phi(t)| <= C(1+|t|).
t = symbols('t', real=True)
lam, alpha = symbols('lambda alpha', positive=True)
sigmoid, gelu = 1/(1+exp(-t)), t*(1+erf(t/sqrt(2)))/2
table = {
    'tanh': (tanh(t), tanh(t)), 'SeLU': (lam*t, lam*alpha*(exp(t)-1)), 'ReLU': (t, S.Zero),
    'sigmoid': (sigmoid, sigmoid), 'GELU': (gelu, gelu), 'CELU': (t, exp(t)-1), 'ELU': (t, exp(t)-1),
}
for right, left in table.values():
    assert limit(right/(1+t), t, oo).is_finite and limit(left/(1-t), t, -oo).is_finite
print('Table S.1 (p. 19), at most linear growth:', *table)
# exp(t) <= exp(|t|) is covered for sub-Gaussian weights. The uniform law of variance one is sub-Gaussian:
# its moment generating function sum 3^n t^(2n)/(2n+1)! is at most exp(t^2/2) = sum t^(2n)/(2^n n!),
# because (2n+1)!/(6^n n!) is 1 at n = 0 and grows by the factor (2n+3)/3 >= 1.
n = symbols('n', integer=True, nonnegative=True)
assert integrate(t**2/(2*sqrt(3)), (t, -sqrt(3), sqrt(3))) == 1
assert simplify((2*n+2)*(2*n+3)/(6*(n+1)) - (2*n+3)/3) == 0

# The growth condition: use two blocks of s equal entries, with zeros elsewhere.
s = symbols('s', positive=True, integer=True)
d = 100**(4*s)
x, y = sqrt(d/s)*Matrix([1, 0]), sqrt(d/s)*Matrix([0, 1])
assert s*x.dot(x) == s*y.dot(y) == d and x.dot(y) == 0
assert x[0]/sqrt(d) == y[1]/sqrt(d) == 1/sqrt(s)
u, v = sqrt(99), -1/sqrt(99)
p = Rational(1, 100)
assert p*u + (1-p)*v == 0 and p*u**2 + (1-p)*v**2 == 1
print('weights:', u, v, 'probabilities:', p, 1-p)
c = Rational(1, 16)
scale = (1-4*c)**Rational(1, 4)
# Gaussian integral of the nth power of the activation.
def avg(n):
    assert 2*n*c < 1
    return scale**n/sqrt(1-2*n*c)


assert scale**4 == Rational(3, 4) and avg(2) == 1
assert avg(1)**2 == 4*sqrt(3)/7
print('c, normalization, prediction:', c, avg(2), avg(1)**2)
q = p**(2*s)
assert simplify(q*sqrt(d)) == 1
a = s*u*x[0]/sqrt(d)
assert a == s*u*y[1]/sqrt(d) == sqrt(99*s)
variance = q*(1-q)/d
assert simplify(variance/(q/2)**2 - 4*(1-q)/(d*q)) == 0
rate = 2*c*a**2/s + log(p)*2
assert simplify(rate - Rational(99, 8) + 2*log(100)) == 0 and rate > 0
bound = q/2*(scale*exp(c*a**2))**2
assert simplify(bound/(sqrt(3)/4*exp(rate*s))) == 1
print('lower bound exponent per s:', rate)
print('OK')
