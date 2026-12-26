from fractions import Fraction as F
from math import log
import sympy as s

x = s.symbols('x', real=True)
g = x*x - 1
alpha, eps = F(100), F(1, 100)
assert s.diff(g, x).subs(x, 1) == 2 and s.diff(g, x).subs(x, -1) == -2
assert g.subs(x, 0) == -1 and g.subs(x, 1) == 0
mg = max(abs(F(-1)), abs(F(0)))
cut_arg = (mg + eps) / eps
cut = log(float(cut_arg)) / float(alpha)
inward = alpha * eps / 2
# Stationarity for an arbitrary cubic: integration by parts works identically
# for any C^2 function, with only its endpoint derivatives remaining.
a, b, c, d = s.symbols('a b c d')
phi = a + b*x + c*x**2 + d*x**3
p = F(1, 6)
atom = p / inward
boundary_mass = 2 * atom
interior_mass = 2 * p
assert interior_mass + boundary_mass == 1
L_integral = s.Rational(p.numerator, p.denominator) * s.integrate(s.diff(phi, x, 2), (x, -1, 1))
L_integral += s.Rational(atom.numerator, atom.denominator) * s.Rational(inward.numerator, inward.denominator) * (s.diff(phi, x).subs(x, -1) - s.diff(phi, x).subs(x, 1))
assert s.expand(L_integral) == 0
second = p * F(2, 3) + boundary_mass
target_second = F(1, 3)
w_bound = (second - target_second) / 2
assert second == F(7, 9) and w_bound > 0
assert inward == F(1, 2) and boundary_mass > 0 and p > 0
# Ito drift of the second moment as a function of endpoint mass m.
m = s.symbols('m')
inside = s.diff(x**2, x, 2)
endpoint = -inward * x * s.diff(x**2, x)
assert endpoint.subs(x, -1) == endpoint.subs(x, 1)
rate = s.expand((1-m)*inside + m*endpoint.subs(x, 1))
assert rate == 2 - 3*m and rate.subs(m, boundary_mass) == 0
assert rate.subs(m, 0) > 0 and rate.subs(m, F(1, 3)) >= 1
assert s.maximum(x**2, x, s.Interval(-1, 1)) == 1
# Normal reflection: test functions satisfy phi'(-1) = phi'(1) = 0. The uniform law is
# then preserved, and its density at the endpoints is not zero.
uniform = F(1, 2)
slope = s.diff(phi, x)
neumann = s.solve([slope.subs(x, -1), slope.subs(x, 1)], [b, c], dict=True)[0]
reflected_integral = s.integrate(s.diff(phi, x, 2).subs(neumann), (x, -1, 1)) / 2
assert reflected_integral == 0 and uniform > 0
print('second moment rate =', rate)
print('alpha =', alpha, 'epsilon =', eps, 'M_g =', mg)
print('t_cut = ln(%s)/%s = %.8f' % (cut_arg, alpha, cut))
print('boundary gradients = -2, 2; inward drift =', inward)
print('interior density =', p, 'endpoint masses =', atom, 'boundary mass =', boundary_mass)
print('interior mass =', interior_mass, 'generator integral =', L_integral)
print('second moments =', second, 'and', target_second, '; W2 lower bound =', w_bound)
print('with reflection: generator integral =', reflected_integral, '; endpoint density =', uniform)
print('OK')
