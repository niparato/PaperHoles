from itertools import combinations
from sympy import Matrix, Rational, diag, eye, sqrt, symbols, diff, log, zeros

print('Theorem 4.2 p. 5; (13), (24) p. 13, (35) p. 14')
d = 4
n, m = d + 1, d - 1
g = Rational(1, d**4)
b = 1 + Rational(1, m)
u = Matrix([1]*m + [-1])/sqrt(d)
x = Matrix([1]*m + [b-1])
P = eye(d).row_join(u)
assert g > 0 and P.shape == (d, n) and d < n and P.rank() == d
assert P*P.T == eye(d) + u*u.T and u.dot(u) == 1
assert (P*P.T).eigenvals() == {1: m, 2: 1}
assert x == sqrt(d)*u + b*P[:, m]
assert all(P[:, i].row_join(x).rank() == 2 for i in range(n))
for i, j in combinations(range(n), 2):
    B = P[:, [i, j]]
    assert (B.T*B-eye(2))**2 == eye(2)*(Rational(1, d) if j == d else 0)
assert 1/sqrt(d) < 1
print('d, n, gamma, condition, RIP:', d, n, g, sqrt(2), 1/sqrt(d))


def evaluate(t):
    assert len(t) == n and min(t) >= 0
    D = P*diag(*map(sqrt, t))
    H = g*eye(d) + D*D.T
    A = eye(n) + D.T*D/g
    C = A.inv()
    W = D.T*H.inv()
    assert C.is_positive_definite and W.shape == (n, d)
    assert A*W == D.T/g
    y = W*x
    r = x-D*y
    q = x.dot(H.inv()*x)
    # Expected squared residual and encoder penalties in (13).
    energy = (r.dot(r)+(D*C*D.T).trace())/g + C.trace()+y.dot(y)
    assert energy == q+n and g**d/C.det() == H.det() > 0
    print('t, quadratic, determinant:', t, q, H.det())
    return H, q, H.det()


t = [v**2-g for v in x] + [0]
assert min(t[:d]) > 0
H, q, h = evaluate(t)
assert H == diag(*(v**2 for v in x)) and q == d and h == Rational(1, m**2)
s, a = symbols('s a', positive=True)
assert diff(a**2/s + log(s), s).simplify() == (s-a**2)/s**2
left = u.dot(H.inv()*x)**2
right = u.dot(H.inv()*u)
assert left == 0 and right-left == m > 0
print('(35) left, right:', left, right)
T, Q, det = evaluate([0]*m+[b**2, d])
y = Matrix([0]*m+[1, 1])
assert P*diag(*([0]*m+[b, sqrt(d)]))*y == x and Q <= y.dot(y) == 2
assert (T-g*eye(d)).rank() == 2 and g+b**2+d < 2*d
assert det < g**(d-2)*(2*d)**2 <= Rational(4, d**6) < h
gap = q-Q+log(h/det)
assert gap > d-2 and round(float(gap), 4) == 9.2211
print('determinant about', format(float(det), '.6g'))
print('gap about', round(float(gap), 4))
# Repair: all t_j > 0 is never a local minimum; exact test at t = (1, ..., 1).
outer = [P[:, j]*P[:, j].T for j in range(n)]
assert Matrix([list(M) for M in outer]).rank() == n
S = g*eye(d) + sum(outer, zeros(d))
v = S.inv()*x
k = Matrix.hstack(*[M*v for M in outer]).nullspace()[0]
K = P*diag(*k)*P.T
# Sigma(t+tau*k)*v = x for all tau; second derivative of log det is -trace((S^-1 K)^2).
assert K*v == zeros(d, 1) and ((S.inv()*K)**2).trace() > 0
print('linearly independent matrices phi_j phi_j^T:', n, 'of', n)
print('OK')
