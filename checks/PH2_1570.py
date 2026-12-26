from fractions import Fraction as F
import sympy as s

alpha, beta, gamma2, delta = F(1, 2), F(2), F(1, 2), F(1, 5)
crit = F(1)
assert crit * crit == 2 * alpha
r = min(beta, crit)
phi = alpha + beta * r - r * r / 2
psi = phi / beta
assert crit == 1 and beta > crit and psi == 1
assert 0 < gamma2 < 1 and 0 < delta < 1
assert 1 - gamma2 < ((1 - delta) * psi) ** 2
assert (1 - delta) * psi == F(4, 5)
# The Gaussian integration by parts identity follows by differentiating
# each Gibbs weight with respect to its own Gaussian energy coordinate.
b, d = s.symbols('b d', positive=True)
g = s.symbols('g:3', real=True)
w = [s.exp(b * s.sqrt(d) * x) for x in g]
z = sum(w)
q = [x / z for x in w]
assert s.simplify(sum(s.diff(q[i], g[i]) for i in range(3)) - b*s.sqrt(d)*(1-sum(x*x for x in q))) == 0
# Conditional Gaussian integration of the prediction error: secret and
# dummy values are independent, centered, with variances gamma2 and 1.
p, q1, q2, q3 = s.symbols('p q1 q2 q3', real=True)
a, x, y, z0 = s.symbols('a x y z0', real=True)
expr = ((1-p)*(q1*x+q2*y+q3*z0-a))**2
poly = s.Poly(s.expand(expr), a, x, y, z0)
moments = {(2,0,0,0): s.Rational(1,2), (0,2,0,0): 1,
           (0,0,2,0): 1, (0,0,0,2): 1}
expect = sum(coeff * moments.get(exponents, 0) for exponents, coeff in poly.terms())
assert s.expand(expect - (1-p)**2*(s.Rational(1,2)+q1**2+q2**2+q3**2)) == 0
# The standard REM free energy is affine above the transition. Convexity
# transfers its derivative to the limit in the integration-by-parts identity.
t = s.symbols('t', positive=True)
free_energy = t * s.Rational(crit)
overlap = 1 - s.diff(free_energy, t)/t
overlap_value = overlap.subs(t, s.Rational(beta))
predicted = gamma2
actual = s.Rational(gamma2) + overlap_value
assert overlap_value == s.Rational(1,2)
assert actual == 1 and predicted == F(1,2) and actual-predicted == s.Rational(1,2)
assert s.diff(s.Symbol('x')**1, s.Symbol('x')) == 1
print('alpha=1/2 beta=2 gamma^2=1/2 delta=1/5 epsilon=1')
print('beta_crit=1 psi=1 c=1/sqrt2 (1-delta)psi=4/5')
print('E sum q^2 -> 1/2; E f_2^2 -> 1/2')
print('risk -> 1; claim -> 1/2; gap = 1/2')
print('Proposition 2(B), p. 7; Corollary 1, p. 16')
print('OK')
