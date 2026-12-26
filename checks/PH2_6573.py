import sympy as s

u, v, t = s.symbols('u v t', real=True)
r, h = s.symbols('r h', positive=True)
z = s.Matrix([u, v])
I = s.eye(2)
R = s.Matrix([[s.cos(t), -s.sin(t)], [s.sin(t), s.cos(t)]])
rho = I
q = 1 + z.dot(z)
assert q.is_positive
f = s.Matrix([s.sqrt(q), 0])
J = f.jacobian(z)


def at(expr, point):
    return expr.subs({u: point[0], v: point[1]}, simultaneous=True)


assert s.trigsimp(R.T * R) == I and s.trigsimp(R.det()) == 1
assert rho.T * rho == I and rho * rho == rho
assert s.trigsimp(at(f, R*z)) == rho*f
assert s.simplify(at(J, R*z) - J*R.T).is_zero_matrix
assert J.row(0) == z.T / s.sqrt(q) and J.row(1).is_zero_matrix
x = s.Matrix([r, 0])
a, b = s.Matrix([0, 1]), s.Matrix([1, 0])
G, P = h*a, h*b
velocity = (R*x).diff(t).subs(t, 0)
assert velocity == r*a and velocity.dot(P) == 0
assert G + P == s.Matrix([h, h]) and G.norm() == P.norm() == h
assert (x+G).dot(x+G) == r**2+h**2 > r**2
H = at(s.hessian(f[0], z), x).applyfunc(s.simplify)
scale = s.sqrt(1+r**2)
assert H == s.diag(scale**-3, scale**-1)
ratio = s.simplify((H*a).norm() / (H*b).norm())
assert ratio == 1+r**2
print('A.2, p. 20: squared radii', r**2, (x+G).dot(x+G))
print('Hessian:', H, 'limiting ratio:', ratio, 'at r=3:', ratio.subs(r, 3))

values = {r: 3, h: s.Rational(1, 1000)}


def change(step):
    diff = (at(J, x+step) - at(J, x)).subs(values)
    assert diff.row(1).is_zero_matrix
    return diff.row(0).norm()


tangent, normal = change(G), change(P)
assert tangent > normal > 0
print('h =', format(float(values[h]), '.3f'))
print('D_G =', tangent.evalf(12), 'D_perp =', format(float(normal), '.16f'))
print('OK')
