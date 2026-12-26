from sympy import Interval, Matrix, diag, eye, simplify, solve_univariate_inequality, sqrt, symbols

print('Proposition 2.1 (p. 4); D.2 and D.3 (p. 27); proof (p. 28)')
M = eye(2)
r = 1
Xmax = Amax = 1
e1, e2 = M.columnspace()
assert M.rank() == 2 > r

# The scalar t is unrestricted, including for the linear map U(Vx).
a, b, t = symbols('a b t', real=True)
B = Matrix([a, b])
y = Matrix(symbols('y1 y2', real=True))
for col, x in [(B, Matrix([-b, a]) / sqrt(B.dot(B))), (B*0, e1)]:
    # First branch: (a,b) != (0,0). Second branch: zero column.
    assert col.shape == (M.rows, r)
    assert simplify(x.dot(x)) == Xmax**2
    assert simplify(x.dot(col)) == 0
    err = M*x - col*t
    sq = simplify(err.dot(err))
    lower_sq = sq.subs(t, 0)
    assert simplify(sq - lower_sq) == col.dot(col)*t**2
    assert (col.dot(col)*t**2).is_nonnegative and lower_sq == 1
    print('squared error:', sq)

    # Pointwise comparison before averaging over the input distribution.
    P = col*col.T / col.dot(col) if col != B*0 else M*0
    assert (P*M).rank() <= r
    residual = M*y - P*M*y
    extra = P*M*y - col*t
    assert simplify(residual.dot(extra)) == 0
    err = M*y - col*t
    assert simplify(err.dot(err) - residual.dot(residual) - extra.dot(extra)) == 0

U, V = e1, e1.T
best = U*V
assert best == diag(1, 0) and best.rank() == r
R = M - best
assert R == diag(0, 1) and R*e2 == e2
epsilon = R.norm(2)
assert epsilon == sqrt(lower_sq) == 1
c = symbols('c', positive=True)
gap = sqrt(lower_sq) - c*epsilon
assert gap == 1-c
assert Interval.open(0, 1).is_subset(solve_univariate_inequality(gap > 0, c, relational=False))
print('linear optimum:', epsilon, 'minimum guaranteed gap:', gap)

A, B = e2.T, e2
assert A.shape == (r, M.cols) and B.shape == (M.rows, r)
assert A.norm(2) <= Amax and A.norm(2)*Xmax <= 1
assert (A*e1)[0] == 0 and (A*e2)[0] == 1
single = B*t
plus = best*e1 + single
assert plus - single == e1 and plus[0] == 1 and single[0] == 0
print('at e1, augmented vs single:', plus.T, single.T)
u, z = symbols('u z', real=True)
x = Matrix([u, z])
assert (A*x)[0] == z
residual = M*x - (best*x + B*t)
assert residual.dot(residual) == (z-t)**2
print('augmented squared error for t=sigma(z):', residual.dot(residual))
print('OK')
