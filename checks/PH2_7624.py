from sympy import Matrix, Rational as R, diag, eye, log, prod, symbols, zeros

print('Theorem 1 pp. 10-11; Theorem 4(a) p. 14; (21)-(22) p. 32')
print('matrix indices: 11 12 21 22')
I = eye(2)
T = Matrix([[1, 1], [1, -1]])
Q = [I, I, I, diag(2, 1), diag(1, 3), Matrix([[2, 1], [1, 2]])]
o = zeros(2, 1)
mu = [o, I[:, 0], I[:, 1], o, o, o]
points = range(len(Q))
u = symbols('u')
basis = [prod((u-j)/(i-j) for j in points if j != i) for i in points]
assert T.inv() == T/2
assert diag(T.inv(), 1)*diag(T, 1) == eye(3)
a, b, e = symbols('a b e')
# Optional common observation shear and its inverse.
y = Matrix([a, b, e+a**2])
assert y.jacobian([a, b, e]).det() == 1
assert y[2]-y[0]**2 == e


def determinant(params):
    d = len(params[0])
    return Matrix.hstack(*(p-params[0] for p in params[1:d+1])).det()


def model(A):
    noise, latent, slopes, laws = [], [], [], []
    for q, mean in zip(Q, mu, strict=True):
        m = A*mean
        C = A*q.inv()*A.T
        assert C == C.T and C[0, 0] > 0 and C.det() > 0
        P = C.inv()
        r = C[1, 0]/C[0, 0]
        slopes.append(r)
        B = Matrix([[1, 0], [-r, 1]])
        h, V = B*m, B*C*B.T
        assert B.det() == 1 and V.is_diagonal() and min(V.diagonal()) > 0
        assert V[1, 1] == C[1, 1]-C[1, 0]**2/C[0, 0]
        laws.append((B, h, V))
        noise.append((V.inv()*h).col_join(-V.inv().diagonal().T/2))
        latent.append((P*m).col_join(Matrix([-P[0, 0]/2, -P[1, 1]/2, -P[0, 1]])))
    poly = sum(r*l for r, l in zip(slopes, basis)).expand()
    assert poly.is_polynomial(u) and poly.subs(u, 0) == 0
    assert [poly.subs(u, i) for i in points] == slopes and any(slopes)
    dn, dz = determinant(noise), determinant(latent)
    assert dn and dz
    print('slopes', slopes, 'det Ln, Lz:', dn, dz)
    return laws, (dn, dz)


true, d = model(I)
alt, dh = model(T)
assert d == (R(1, 2), -R(1, 2)) and dh == (-R(1, 384), -R(1, 32))
for j in range(2):
    assert I[0, :].col_join(T[j, :]).rank() == 2


# Gaussian log density without the common -log(2*pi).
def density(law, n):
    _, h, V = law
    return -(log(V.det()).expand(log=True) + ((n-h).T*V.inv()*(n-h))[0])/2


def contrast(laws, z):
    base, current = laws[0], laws[3]
    n0, n3 = base[0]*z, current[0]*z
    print('noise at 0 and 3:', list(n0), list(n3))
    return (density(current, n3)-density(base, n3),
            density(current, n3)-density(base, n0))


z = I[:, 0]
left, correct = contrast(true, z)
right, corrected = contrast(alt, T*z)
print('(21), (22), corrected:', left, right, corrected)
assert left == correct == corrected == log(2)/2-R(1, 2)
assert right == log(2)/2-R(11, 36) and left != right
print('OK')
