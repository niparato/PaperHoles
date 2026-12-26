import sympy as s

print('Theorem 3.4 p. 4; Appendix A (34), (35), (39) p. 16; B.4 p. 20')
x, y, u = s.symbols('x y u', real=True)
z = s.Matrix([x, y])
I = s.eye(2)
S = s.diag(2, 3)
assert S.is_positive_definite
r = z.dot(z)/2
g = s.Matrix([r.diff(a) for a in z])
assert g == z and s.hessian(r, z) == I
P = I - g*g.T/g.dot(g)
t = s.Matrix([-y, x])/s.sqrt(z.dot(z))
assert (P-t*t.T).applyfunc(s.cancel) == s.zeros(2)
assert (P*P-P).applyfunc(s.cancel) == s.zeros(2) and P.T == P
assert (P*z).applyfunc(s.cancel) == s.zeros(2, 1)
assert s.cancel(P.trace()) == 1


def log_density(C):
    return -s.log(2*s.pi)-s.log(C.det())/2-z.dot(C.inv()*z)/2


lp = log_density(I)
assert s.Matrix([lp.diff(a) for a in z]) == -z
ratio = s.expand(log_density(S)-lp)
A = s.hessian(ratio, z)/2
assert A == s.diag(s.Rational(1, 4), s.Rational(1, 3))
constant = ratio.subs({x: 0, y: 0})
initial = (A*S).trace()+constant
assert initial.is_positive
score_diff = s.Matrix([ratio.diff(a) for a in z])
assert s.simplify(t.dot(score_diff)*s.sqrt(2*r)/(x*y)).is_nonzero
print('log(q/p)', ratio, 'KL', initial, 'score difference', score_diff.T)

# Frozen projected OU: covariance vP solves the conditional covariance ODE.
c = s.symbols('c', positive=True)
v = 1-s.exp(-2*c)
assert v.subs(c, 0) == 0 and v.diff(c).is_positive
assert (v.diff(c)*P + 2*v*P*P - 2*P*P.T).applyfunc(s.simplify) == s.zeros(2)
rho, theta = s.symbols('rho theta', positive=True)
polar = s.Matrix([s.sqrt(rho**2+u**2), theta+s.atan(u/rho)])
assert s.simplify(polar[0]*polar.jacobian([rho, theta]).det()/rho) == 1
shift = dict(zip(z, z+u*t))
assert s.simplify(lp-lp.subs(shift, simultaneous=True)) == u**2/2
change = s.expand(ratio.subs(shift, simultaneous=True)-ratio)
coeff = s.cancel((A*P).trace())
assert s.simplify((change+change.subs(u, -u))/2-u**2*coeff) == 0
lower = min(A.diagonal())
assert (A-lower*I).is_positive_semidefinite and (v*lower).diff(c).is_positive
print('v', v, 'trace(AP)', coeff, 'KL increase at least', v*lower)

eta, k = s.Rational(1, 8), s.Rational(3, 4)
step_v = 2*eta
post = s.cancel(step_v*P.trace())
pre = eta**2*S.trace()+step_v*I.trace()
assert eta > 0 and 0 < post <= pre <= k < 1
assert step_v*lower > 0
print('eta', eta, 'post', post, 'pre', pre, 'k', k, 'KL increase at least', step_v*lower)
actual = s.diff(v*P.trace()/2, c).subs(c, 0).simplify()
predicted = s.cancel(-g.dot(P*score_diff))
assert actual > predicted == 0
print('initial residual derivative:', actual, 'vs (35):', predicted)
print('OK')
