from itertools import product
from sympy import Rational, symbols, exp, cos, diff, simplify, cancel
from sympy.solvers.inequalities import reduce_rational_inequalities

half = Rational(1, 2)
r, x, d, s, t = symbols('r x d s t', real=True)
bump = exp(-1/(1-4*r**2))
assert diff(bump, r).subs(r, half/2) != 0
assert bump.subs(r, -r) == bump
assert (x**2).subs(x, 0) == 0
radius = half - (-half)  # support bound for the autocorrelation
assert radius == 1
K, J = 7, 13
print('K:', K, J)
for k in (K, J):
    modulation = 1-cos(k*x)
    assert modulation.subs(x, 0) == 0
    assert modulation.subs(x, -x) == modulation
    # At frequency zero A_h(0)=1 and both shifts lie outside the support.
    assert all(abs(shift) > radius for shift in (-k, k))

alpha = 2+d
tau = 1/(1-d**2)
u = 1-1/(2*(1+d))
v = 1-1/(2*(1-d))
b1, b2 = 1-alpha, 3-alpha
for bad in (1-d**2 <= 0, tau <= 0, u < 0, v < 0, b1 >= 0, b2 <= 0):
    assert reduce_rational_inequalities([[d >= -half, d <= half, bad]], d, relational=False).is_empty

L1, L2, eT, eO = noises = symbols('L1 L2 eT eO')
T = L1+L2+eT

def outcome(z):
    return alpha*z+b1*L1+b2*L2+eO

effect = simplify(outcome(1)-outcome(0))
phase = (s*T+t*outcome(T)).expand()
w, y, z, a = [phase.coeff(noise) for noise in noises]
assert (w, y, a) == (s+t, s+3*t, t) and simplify(z-s-alpha*t) == 0
assert simplify(y-w-2*a) == 0
limit = 2*radius+2*radius  # |y-w| plus both band radii
separation = min(abs(i-j) for i, j in product((0, K, -K), (0, J, -J)) if i or j)
print('noncentral separation:', separation, 'limit:', limit)
assert separation == 6 and separation > limit

q = cancel(u*w**2+v*y**2+tau*z**2)
print('observed quadratic:', q)
assert q == 2*s**2+8*s*t+9*t**2
ends = (-half, half)
effects = [effect.subs(d, h) for h in ends]
assert diff(effect, d) == 1 and effects == [3*half, 5*half]
assert effects[1]-effects[0] == 1
print('effects:', *effects, 'gap:', effects[1]-effects[0])
gaussian = exp(-tau*z**2/2)
values = [gaussian.subs({s: -effects[0], t: 1, d: h}) for h in ends]
print('Gaussian factors:', *values)
assert values == [1, exp(-Rational(2, 3))] and values[0] > values[1]
print('OK')
