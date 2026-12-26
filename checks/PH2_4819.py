from sympy import Matrix, Rational, diag, eye, sqrt, symbols, zeros

N = symbols('N', integer=True, positive=True)
d1, d2, r = 2, 1, 1
W0 = zeros(d1, d2)
h = Matrix([Rational(1, 2), 1])
S = Matrix([[1, h[0]], [h[0], 2]])
W = h / sqrt(N)
assert W.shape == W0.shape and N * (W-W0).dot(W-W0) == Rational(5, 4)
assert S.is_symmetric() and S.is_positive_definite
J = S.inv()
assert J.is_positive_definite and J*S*J == J
G = N * (J.inv()/N - (W-W0)*(W-W0).T)
assert G == diag(Rational(3, 4), 1) and G[0, 0] < G[1, 1]
e = eye(d1)[:, 0]
assert G*e == min(G.eigenvals())*e
print('Equations (11), (12), (13): N Omega =', G)


def risk(b):
    A = b / sqrt(b.dot(b))
    assert A.shape == (d1, r) and A.T*A == eye(r)
    curvature = (A.T*J*A)[0]
    assert curvature > 0
    # The constrained likelihood score vanishes at W_hat = P Xbar.
    P = A*A.T*J/curvature
    assert A.T*J*(eye(d1)-P) == zeros(r, d1) and P*A == A
    mean = P*W
    cov = P*(S/N)*P.T
    variance = N*cov.trace()
    assert variance == 1/curvature
    bias = mean-W
    total = N*bias.dot(bias) + variance
    print('b =', b.T, 'scaled mean =', (sqrt(N)*mean).T, 'scaled variance =', variance, 'NR =', total)
    if b == e:
        proj = A*A.T*W
        offset = mean-proj
        squared_bias = N*offset.dot(offset)
        print('scaled squared bias =', squared_bias)
        lhs = variance + squared_bias
        assert lhs == Rational(15, 16) and lhs > 1/curvature
        assert total == lhs + N*(proj-W).dot(proj-W)
        print('Eq. (26), pp. 14-15: scaled LHS =', lhs, 'RHS coefficient =', 1/curvature)
        print('scaled Euclidean projection =', (sqrt(N)*proj).T)
    return total


chosen = risk(e)
other = risk(Matrix([2, 1]))
assert chosen == Rational(31, 16) and other == Rational(29, 16)
assert chosen > other
print('risk gap =', (chosen-other)/N)


def formula(S, h, b):
    """N R(b) from the displayed formula, for any covariance S and any d1."""
    J = S.inv()
    curvature = (b.T*J*b)[0]
    bias = b*(b.T*J*h)[0]/curvature - h
    return bias.dot(bias) + b.dot(b)/curvature


assert formula(S, h, e) == chosen and formula(S, h, Matrix([2, 1])) == other

# Independent extra coordinates with zero displacement and variance 2.
for extra in (1, 2, 6):
    Sx = diag(S, 2*eye(extra))
    hx, ex, bx = [Matrix(list(v) + [0]*extra) for v in (h, e, Matrix([2, 1]))]
    assert Sx - hx*hx.T == diag(Rational(3, 4), 1, 2*eye(extra))
    assert formula(Sx, hx, ex) == chosen and formula(Sx, hx, bx) == other
    print('d1 =', d1+extra, ': same selected line, same two risks')

# Upper bound (47), p. 17, at A = e_1 for the same covariance and h = (1/2, 2).
h47 = Matrix([Rational(1, 2), 2])
right = h47.dot(h47) + (S - h47*h47.T)[0, 0]
error = formula(S, h47, e)
assert right == 5 and error == Rational(41, 8) and error > right
print('Eq. (47), p. 17, h =', h47.T, ': N * right side =', right, ' N * error =', error)
print('OK')
