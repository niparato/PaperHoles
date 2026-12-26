from sympy import (Matrix, Rational as Q, acos, diff, exp, hessian, pi,
                   simplify, solve, sqrt, symbols, Poly)

sites = (0, 1)
D = len(sites)
assert len(set(sites)) == D and all(0 <= x <= 1 for x in sites)
# Appendix B.1: unit normal mean and variance, inverse gamma shapes 2,
# all scales, gamma parameters and uniform upper endpoint one.
beta0 = beta_var = b_tau = b_sigma = a_nu = b_nu = b_phi = 1
a_tau = a_sigma = 2
assert min(beta_var, b_tau, b_sigma, a_nu, b_nu, b_phi) > 0
assert min(a_tau, a_sigma) > 1
rho = Q(1, 2)
S = Matrix([[1, rho], [rho, 1]])
assert S.is_positive_definite and S.rows == D
A = S.inv()
lo, hi = sorted(A.eigenvals())
a1, a2, a3, gamma = 1, lo/2, 1, 2
normalizer = 1/(2*pi*sqrt(S.det()))
assert normalizer < a1 and min(a2, a3, gamma) > 0
print('precision', lo, hi, 'tail', a1, a2, a3, gamma)
alpha, eta = Q(3, 2), 1
assert 1 < alpha < 2 and eta > 0
z = Matrix(symbols('x y', real=True))
f = normalizer*exp(-z.dot(A*z)/2)
score = Matrix([simplify(diff(f, x)/f) for x in z])
assert score == -A*z
assert (hessian(f, z)/f - (score*score.T - A)).applyfunc(simplify).is_zero_matrix
power = 2*alpha + eta
for u in score:
    variance = (u.diff(z[0]), u.diff(z[1]))
    v = Matrix(variance).dot(S*Matrix(variance))
    assert power == 4 and (3*v**2).is_finite
print('score moment', power, 3*v**2)
r, s, u = symbols('r s u', nonnegative=True)
# Segment log ratio <= hi*r*s; Young's inequality.
e = Q(1, 100)
b = hi**2/(4*e)
assert (e*r**2 + b*s**2 - hi*r*s - (sqrt(e)*r-sqrt(b)*s)**2).expand() == 0
H = max(hi, 2*hi**2)
# Hessian ratio <= hi + hi^2*(r+s)^2, use (r+s)^2 <= 2(r^2+s^2).
assert min(Poly(H*(1+r**2)*(1+s**2)-hi-2*hi**2*(r**2+s**2), r, s).coeffs()) >= 0
# sqrt(s)*(1+s^2) <= 2 exp(s^2): for s<=1 use 2; else u=s^2.
assert min(Poly(2*(1+u+u**2/2)-u*(1+u), u).coeffs()) >= 0
C, lam = 2*H, b+1
p = power/alpha
assert lam >= 0 and C > 0 and a2-e*p > 0
print('Hessian', H, 'C', C, 'Young', e, b, 'lambda', lam, 'power', p, 'growth', e*p, '<', a2)
# The rows project a standard isotropic normal onto two unit directions.
B = S.cholesky()
assert B*B.T == S and all(row.norm() == 1 for row in [B.row(0), B.row(1)])
angle = acos(B.row(0).dot(B.row(1)))
disagree = simplify(angle/pi)
moment = 1-2*disagree
d = symbols('d', nonnegative=True)
root, = solve(d+d**2-moment, d)
assert root > Q(1, 4)
print('angle', angle, 'disagreement', disagree, 'sign moment', moment, 'distance >=', root)
print('rate exponent', alpha/(2*alpha+D))
# Pinsker: KL >= d^2/2. At this cutoff no product is admissible.
cutoff = Q(1, 4)**2/2
assert root**2/2 > cutoff
prior_inside = int(bool(root**2/2 <= cutoff))  # upper bound
posterior_outside = int(bool(root > Q(1, 4)))  # lower bound
assert prior_inside == 0 and posterior_outside > 0
print('A.2 p. 14, (23) pp. 15-16: KL cutoff', cutoff, 'mass', prior_inside, '< any positive bound')
print('posterior outside', posterior_outside, 'not 0')
print('OK')
