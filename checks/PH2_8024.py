from sympy import Matrix, eye, symbols, zeros, sqrt, solve, diff, factor, cos, sin, pi, simplify

print('Theorem 15 (p. 17), equations (6)-(8), Corollary 16 (p. 18)')
print('Theorem 19, Corollary 20')
p = Matrix(symbols('x y z', real=True))
I = eye(len(p))
A = -I
h = A*p
# The sphere is a regular level: squared gradient on the level is 4.
r2 = p.dot(p)
grad = Matrix([diff(r2, x) for x in p])
assert (grad.dot(grad) - 4*r2).expand() == 0
assert len(p)-1 == 2
assert A.T*A == I and A*h == p
assert h.jacobian(p) == A
v = zeros(len(p), 1)
s = p.col_join(v)
assert p.dot(v) == 0 and s[:3, :] == p
# The trivial group acts by I and has zero-dimensional orbits.
assert I*I == I and (I*p-p).jacobian(p).rank() == 0
assert A*I == I*A

# Homotopy invariance reduces the two sides of (7) to sphere maps
# induced by orthogonal matrices. Their degrees are the determinants.
deg_F, deg_h = I.det(), A.det()
assert deg_F == 1 and deg_h == -1 and deg_F != deg_h
print('degrees of projected endpoint and target:', deg_F, deg_h)

# Gram matrix of two unit vectors with inner product c.
t, c, d = symbols('t c d', real=True)
G = Matrix([[1, c], [c, 1]])
def norm2(a, b):
    w = Matrix([a, b])
    return w.dot(G*w).expand()

assert norm2(1, 0) == norm2(0, 1) == 1
c_from_d = solve(norm2(1, -1)-d**2, c)[0]
q = norm2(1-t, t).subs(c, c_from_d).expand()
assert q == (1-t*(1-t)*d**2).expand()
mid = solve(diff(q, t), t)[0]
minimum = factor(q.subs(t, mid))
assert 0 < mid < 1 and (q-minimum-d**2*(t-mid)**2).expand() == 0
# Unequal degrees force a zero of the interpolation. At that pair
# the minimum squared norm is zero; the diameter bounds every pair.
diameter = sqrt(norm2(1, -1).subs(c, -1))
positive_roots = [r for r in solve(minimum, d) if r >= 0]
assert positive_roots == [diameter] and diameter == 2
assert norm2(1, 1).subs(c, c_from_d.subs(d, diameter)) == 0
print('minimum squared norm:', minimum, 'at', mid, 'uniform error:', diameter)
# Geodesic flow of the round sphere: start p, initial velocity pi*e with
# |e| = 1 and e.p = 0. The speed stays pi and the acceleration is -pi^2 u.
e = Matrix(symbols('e1 e2 e3', real=True))
a, b = cos(pi*t), sin(pi*t)
u = a*p + b*e
assert (u.diff(t, 2) + pi**2*u).expand() == zeros(3, 1)
assert simplify(diff(a, t)**2 + diff(b, t)**2) == pi**2
assert u.subs(t, 0) == p and u.diff(t).subs(t, 0) == pi*e
assert u.subs(t, 1) == h
print('geodesic with initial speed', pi, 'ends at -p')
print('OK')
