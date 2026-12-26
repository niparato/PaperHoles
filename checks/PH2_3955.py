from sympy import Matrix, diag, eye, sign, sqrt, symbols

A = eye(2)
e1, e2 = A.columnspace()
u = Matrix.hstack(e1, e2)
v = Matrix.hstack(e1, -e2)
assert A.is_symmetric() and A.is_positive_definite and A.det() != 0


def norm(x):
    q = x.dot(A * x)
    return sign(q) * sqrt(abs(q))


def features(x):
    return x[:, 0] / norm(x[:, 0]), x.T * A * x


def f(x):
    return x[:, 1]


# Columns encode the diagonal action. Projection commutes even with arbitrary g.
g = Matrix(2, 2, symbols('a b c d'))
x = Matrix(2, 2, symbols('s t w z'))
assert f(g * x) == g * f(x)
z = x[:, 0]
assert z.dot(A * z) == sum(t**2 for t in z)
# Orthogonality makes the change in the quadratic form vanish.
change = (g*z).dot(A * g*z) - z.dot(A*z)
assert (change - z.dot((g.T*g - eye(2))*z)).expand() == 0

for pair in (u, v):
    assert pair.shape == (2, 2) and pair.rank() == 2
    assert all(norm(col) == 1 for col in pair.columnspace())
    direction, M = features(pair)
    assert direction == e1 and M == eye(2)
    print('direction, Gram, output:', direction.T, M, f(pair).T)
    # Repair: the rotation with the second direction as first column.
    a, b = pair[:, 1] / norm(pair[:, 1])
    rotation = Matrix([[a, -b], [b, a]])
    assert rotation.T * A * rotation == A and rotation.det() == 1
    assert rotation * (sqrt(M[1, 1]) * e1) == f(pair)
    print('M_22 =', M[1, 1])

assert features(u) == features(v) and f(u) != f(v)
assert f(u) == e2 and f(v) == -e2
assert norm(f(u) - f(v)) == 2
print('Theorem 4.3 (p. 5): output distance', norm(f(u) - f(v)))

# The unique map taking the basis u to a target pair y is y * u^{-1}.
S, R = u * u.inv(), v * u.inv()
assert S == eye(2) and R == diag(1, -1) and S != R
assert R.T * A * R == A and R * u == v and R * e1 == e1
assert R * f(u) == f(v) != f(u)
print('C.7 (p. 25), analogue of Theorem 4.2, (56) (p. 23):', S, R)
print('OK')
