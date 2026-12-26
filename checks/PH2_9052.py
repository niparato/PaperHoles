from sympy import (Matrix, Rational as Q, asin, atan, cos, diff, diag, eye,
                   factorial, integrate, ones, pi, simplify, sqrt, symbols)

print('Appendix C.2 p. 14; Algorithm 1 p. 6; Remark 1 p. 5; Eqs. 6-8, 14-17')
r, w = Q(9, 40), -Q(1, 2)
W = Matrix([[1, w], [w, 1]])
C = r * ones(2)
R = W.row_join(C).col_join(C.row_join(W))
assert R.is_symmetric() and R.diagonal() == ones(1, 4)
assert R.is_positive_definite and diag(W, W).is_positive_definite
assert C.rank() == 1
print('r =', r, 'R =', R, 'eigenvalues:', R.eigenvals())
s, e = Matrix([1, 1])/sqrt(2), Matrix([1, -1])/sqrt(2)
u, v = s.dot(W*s), e.dot(W*e)
F = (s/sqrt(u)).row_join(e/sqrt(v))
assert F.T*W*F == eye(2) and C*e == C.T*e == Matrix([0, 0])
h = (F.T*C*F)[0, 0]
assert F.T*C*F == diag(h, 0) and 0 < h < 1
print('sum and difference variances:', u, v, 'canonical correlations:', h, 0)

# Gaussian sign moment from the angle between two unit vectors.
a = symbols('a', real=True)
b = 2*asin(a)/pi
for t in (w, r, 0):
    assert abs(t) < 1 and abs(b.subs(a, t)) < 1  # both cell types positive
    assert diff(b, a).subs(a, t) > 0
assert e.dot(ones(2)*e) == 0  # equal cross moments cancel
m = simplify(1-b.subs(a, w))
assert m == Q(4, 3)
c = simplify(1/(v*diff(b, a)))
assert simplify(c.subs(a, r)/c.subs(a, 0)-sqrt(1-r**2)) == 0
print('sign difference variance:', m, 'projected slope:', c)

# In each quadrant A=+1 below angle theta, -1 above. E[radius^2]=2.
x = symbols('x', real=True)
theta = atan(sqrt(u/v))
assert theta == pi/6
assert 4*theta/pi-1 == b.subs(a, w)
H = simplify(4/pi*integrate(2*cos(x)**2-1, (x, 0, theta)))
assert H == sqrt(3)/pi
cov_min = H**2*h**2/factorial(2)
perm = simplify(c.subs(a, 0)**2*m**2)
actual_min = simplify(c.subs(a, r)**2*(m**2+cov_min))
ratio = simplify(actual_min/perm)
print('angle:', theta, 'Hermite moment:', H, 'covariance >=', cov_min)
print('permutation scale:', perm, 'sampling scale >=', actual_min)
print('ratio >=', 1-r**2, 'times (1 +', simplify(cov_min/m**2), ')')
assert pi < Q(22, 7) and Q(22, 7)**2 < 10
bound = ratio.subs(pi, sqrt(10))
assert bound > 1 and actual_min > perm > 0
print('using pi^2 < 10: ratio >', bound)
print('OK')
