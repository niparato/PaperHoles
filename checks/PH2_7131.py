from sympy import Matrix, Rational as Q, diag, eye, sqrt, symbols, zeros

print('Proposition 5.2(1), Definition 5.1 (p. 6); Appendix B (pp. 13-14)')
W0 = Matrix([[1, 1], [1, -1]])
s, alpha, w0 = Q(1, 2), Q(1, 8), 1
rs, cs = Matrix([2, 1])/3, Matrix([1, 2])/3
r = c = Matrix([1, 1])/2
assert W0.shape == (2, 2) and 0 < alpha <= 1 and 0 < s < 1
assert min(map(abs, W0)) >= w0 > 0
for gate in (rs, cs, r, c):
    assert all(alpha < x < 1 for x in gate)
    assert sum(x != 0 for x in gate) == 2 >= 1-s

# Row-major sign change from W to Z.
D = diag(*W0)
assert D.T*D == eye(4)
d, v = Matrix([1, -7, 5, 1]), Matrix([1, -1, -1, 1])
H = eye(4) - d*d.T/d.dot(d) + v*v.T/v.dot(v)
assert d.dot(d) == 76 and v.dot(v) == 4 and H*d == v
basis = d.row_join(v)
restriction = (basis.T*basis).inv()*basis.T*H*basis
assert H*basis == basis*restriction
assert restriction == Matrix([[0, -Q(1, 19)], [1, 2]])
print('d squared norm:', d.dot(d), 'restriction:', restriction)
# Verify the extremal curvatures in W and the global quadratic PL bound.
K = D.T*H*D
spectrum = K.eigenvals()
t = sqrt(1 - d.dot(v)**2/(d.dot(d)*v.dot(v)))
beta = 1-t
assert K.is_symmetric and spectrum == {beta: 1, 1: 2, 1+t: 1}
assert beta > 0 and all(x*x >= beta*x for x in spectrum)
print(f'eigenvalues: 1, 1, 1 +/- sqrt({t**2})')

p = Matrix(symbols('r1 r2 c1 c2'))
W = diag(*p[:2])*W0*diag(*p[2:])
Z = W0.multiply_elementwise(W)
assert Z == p[:2, :]*p[2:, :].T
u = Matrix(Z-rs*cs.T).reshape(4, 1)
F = 1 + u.dot(H*u)/2
opt = dict(zip(p, rs.col_join(cs)))
point = dict(zip(p, r.col_join(c)))
assert u.subs(opt) == zeros(4, 1) and F.subs(opt) == 1
res = u.subs(point)
G = (H*res).reshape(2, 2)
assert res == d/36 and G == v.reshape(2, 2)/36
assert G*c == G.T*r == zeros(2, 1)
grad = Matrix([F.diff(x) for x in p]).subs(point)
assert grad == (G*c).col_join(G.T*r)
gap = F.subs(point)-F.subs(opt)
lhs = grad.dot(grad)/2
assert lhs == 0 and gap == Q(1, 648) > 0
print('u:', res.T, 'G:', G)
print('PL left:', lhs, 'right: beta_gates times', gap)

J = W.reshape(4, 1).jacobian(p).subs(point)
A = J.T*J
for i in range(A.rows):
    radius = sum(abs(A[i, j]) for j in range(A.cols) if i != j)
    assert A[i, i] == radius == Q(1, 2)
assert J*r.col_join(-c) == zeros(4, 1)
assert min(A.eigenvals()) == 0
loss_grad = D.T*H*res
assert loss_grad.norm() > 0 and J.T*loss_grad == grad
print('Gershgorin center and radius:', A[0, 0], radius, 'minimum eigenvalue:', min(A.eigenvals()))
print('OK')
