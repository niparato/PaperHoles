import sympy as sp

Q = sp.Rational
I2, I4 = sp.eye(2), sp.eye(4)

# The example for Theorem 9: 4-cycle with self-loops (every degree is 3), half a rotation as weight.
cycle = sp.Matrix(4, 4, lambda i, j: int((i - j) % 4 in (1, 3)))
P = (cycle + I4) / 3
W = sp.Matrix([[0, -1], [1, 0]]) / 2
X = sp.Matrix([[5, 1], [-1, 7], [-1, 0], [0, 1]]) / 6
Y = sp.Matrix([[1, 0], [0, 1], [0, 0], [0, 0]])
L = sp.Matrix([[0, -1, 1, 7], [1, 0, 5, -1]]) / 2
assert P * 3 == sp.Matrix([[1, 1, 0, 1], [1, 1, 1, 0], [0, 1, 1, 1], [1, 0, 1, 1]])

# Assumptions
assert Y == P * Y * W + X
eigP = P.eigenvals()
assert P == P.T and max(abs(e) for e in eigP) == 1  # |P|_2 = 1
assert all(1 - e >= 0 for e in eigP)  # I - P is positive semidefinite
assert W.T == -W and W.T * W == I2 / 4  # |W|_2 = 1/2
assert (sp.eye(8) - sp.kronecker_product(W.T, P)).det() != 0
absolute = sp.kronecker_product(P, W).applyfunc(abs)
assert all(sum(absolute.row(i)) == Q(1, 2) for i in range(8))  # constant row sums: Perron eigenvalue 1/2
print('Theorem 9 (p. 12), Section 6.1 (p. 12): identity activation, n=4, d=d_0=2, W_x=I_2')
print('Lemma 5 (p. 10): |W_p|_2 |P|_2 = 1/2 < 1; p. 5: eigenvalue 1/2 < 1; p. 32: normalized adjacency')

# Lower bound for every solution of the equation of Theorem 9 (p. 12) and Theorem 23 (p. 43)
assert L * X == sp.zeros(2, 2) and L * Y == W and L * P * Y == I2
lam, a = sp.symbols('lam a', real=True)
shifted = W - lam * I2
assert (shifted.T * shifted).expand() == ((lam**2 + Q(1, 4)) * I2).expand()
L2 = (L * L.T).trace()
assert L2 == Q(39, 2)
assert sp.expand(5 * (a**2 + Q(1, 4)) - (1 + a)**2 - (2 * a - Q(1, 2))**2) == 0
bound2 = 1 / (5 * L2)
assert bound2 == Q(2, 195) and bound2 > Q(1, 10)**2
print('|L|_F^2 =', L2, ' |Y\' - Y*|_F^2 >=', bound2, '> (1/10)^2 for every width d\'')

# The step of the proof: Theorem 23 (p. 43) and the real matrix on p. 44
assert set(W.eigenvals()) == {sp.I / 2, -sp.I / 2}
Li = sp.diag(Q(1, 2), -Q(1, 2))  # imaginary part of Lambda, its real part is 0
real_matrix = sp.Matrix(sp.BlockMatrix([[sp.zeros(2, 2), Li], [-Li, sp.zeros(2, 2)]]))
assert real_matrix != real_matrix.T
print('p. 43: eigenvalues of W_p are +-i/2; p. 44: the real matrix is not symmetric')

# Repair for the example, in the form of Theorem 10 (p. 13): H = P H S + X V and H R = Y*
powers = sp.Matrix.hstack(*[(P**k).vec() for k in range(4)])
r = powers.rank()
lams = [Q(1, 2), -Q(1, 2), Q(1, 4)]
inverses = [(I4 - x * P).inv() for x in lams]
assert r == len(lams) == sp.Matrix.hstack(*[m.vec() for m in inverses]).rank()
H = sp.Matrix.hstack(*[m * X for m in inverses])
S = sp.diag(*[x * I2 for x in lams])
V = sp.Matrix.hstack(I2, I2, I2)
R = H.T * (H * H.T).inv() * Y
assert S == S.T and H == P * H * S + X * V and H * R == Y
print('Theorem 10 (p. 13) form: r =', r, ' width', r * 2, ' H R = Y* exactly')
print('OK')
