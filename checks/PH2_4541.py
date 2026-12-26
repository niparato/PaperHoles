from sympy import (Function, Matrix, Rational, S, atan, cos, diag, diff, eye,
                   hessian, integrate, oo, pi, simplify, sin, sqrt, symbols)
from sympy.calculus.util import continuous_domain

s, u, v, z, theta, x = symbols('s u v z theta x', real=True)
ell = s * atan(s) / 2
assert ell.subs(s, -s) == ell and ell.subs(s, 0) == 0
for order in range(3):
    assert continuous_domain(diff(ell, s, order), s, S.Reals) == S.Reals
loss = ell.subs(s, u-v)
H = simplify(diff(loss, u, 2))
assert H == 1 / (1+(u-v)**2)**2 and H.is_positive
assert diff(loss, u).subs(u, v) == 0
print('Definition 2.1: H =', H, 'rank 1')

f = theta*x
pair = tuple(f.subs(x, a) for a in (1, 0))
assert pair == (theta, 0)
objective = loss.subs({u: pair[0], v: pair[1]})
speed = diff(objective, theta)
a, b = 1, 6
assert b > a and simplify(diff(speed, theta)).is_positive
minimum = speed.subs(theta, a)
assert minimum == pi/8 + Rational(1, 4) and minimum > 0
print('minimum speed', minimum, 'T <=', (b-a)/minimum)

h = Function('h', real=True)(z)
G = diff(h, z)**2 * H.subs(u, h)
angle = atan(h-v)
assert simplify(diff(angle, z)**2 - G) == 0
eps = Rational(1, 2)
assert 0 < eps < 1
required = (b-a)*sqrt(1-eps)
density = sqrt(H.subs({u: s, v: 0}))
length = integrate(density, (s, -oo, oo))
assert length == pi and required > length
print('Theorem 3.2 (p. 4):', required, '= 5/sqrt(2) >', length, 'gap', required-length)

# Appendix B.2: the identity head gives the initial pullback H(z,0).
base = H.subs({u: z, v: 0})
ideal = integrate(sqrt(base), z)
assert simplify(diff(ideal, z)**2 - base) == 0
frozen = diff(ideal, z)**2 * base
moving = diff(ideal, z)**2 * H.subs({u: ideal, v: ideal.subs(z, 0)})
assert base.subs(z, a) == Rational(1, 4)
assert frozen.subs(z, a) == Rational(1, 16) and frozen.subs(z, a) != 1
assert moving.subs(z, a) <= base.subs(z, a) < 1
print('B.2 (p. 18):', ideal, 'G(1) =', base.subs(z, a), 'frozen =', frozen.subs(z, a), 'moving =', moving.subs(z, a), 'target = 1')

# Repair: periodic rotations with mean zero for r = 2 and r = 3; block sums give every larger r.
t, w, p = symbols('t omega p', positive=True)
y, q = symbols('y q', real=True)
Q2 = Matrix([[cos(t), -sin(t)], [sin(t), cos(t)]])
Q3 = diag(Q2, 1) * diag(1, Q2.subs(t, 2*t))
for Q in (Q2, Q3):
    assert simplify(Q.T*Q) == eye(Q.rows) and simplify(Q.det()) == 1
    assert Q.applyfunc(lambda entry: integrate(entry, (t, 0, 2*pi))).is_zero_matrix

# r = 2 with the loss ell(|u-v|) on R^2 and the trajectory (t, 0), 1 <= t <= 6: a head in the coordinates (t, y)
# with Jacobian Q2(omega*t) on the trajectory and outputs within 2/omega of v = h(0, 0) = 0.
turn = Q2.subs(t, w*t)
head = Matrix([sin(w*t), 1-cos(w*t)])/w + y*turn[:, 1]
assert simplify(head.jacobian([t, y]).subs(y, 0) - turn).is_zero_matrix
assert head.subs({t: 0, y: 0}).is_zero_matrix
path = head.subs(y, 0)
assert simplify(path.dot(path) - (2*sin(w*t/2)/w)**2) == 0
# At distance p from v the loss Hessian has the eigenvalues ell''(p) and ell'(p)/p, the mean of ell'' over [0, p].
radial = diff(ell, s, 2)
near = hessian(ell.subs(s, sqrt(p**2+q**2)), (p, q)).subs(q, 0)
assert simplify(near - diag(radial, diff(ell, s)/s).subs(s, p)).is_zero_matrix
# ell'' decreases from 1, so both eigenvalues lie in [ell''(2/omega), 1] and |G - I| <= sqrt(2)*(1 - ell''(2/omega)).
assert radial.subs(s, 0) == 1 and simplify(diff(radial, s) + 4*s/(1+s**2)**3) == 0
bound = sqrt(2)*(1-radial.subs(s, Rational(2, 5)))
assert bound < eps
print('Repair: mean-zero rotations for r = 2, 3; for r = 2 and omega = 5, |G-I| <=', bound, '<', eps)
print('InfoNCE (p. 15): r = k-1, so r >= 2 for k >= 3')
print('OK')
