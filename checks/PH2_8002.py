from itertools import product
from sympy import Matrix, Rational, diag, exp, eye, limit, oo, sqrt, symbols, zeros

print('Theorem 11 p. 21; Definition 7 p. 16; (10)-(12), (14)-(20); Theorem 10 pp. 19-20, (33)-(34)')
X = Matrix([(s, 3+a, 3+b) for s, a, b in product((2, -2), (1, -1), (1, -1))]).T
d, n = X.shape
Q = Matrix([[int(s == t) for t in (2, -2)] for s in X.row(0)])
c = Q.cols
assert (d, n, c) == (3, 8, 2) and Q.T*Q == 4*eye(c)
assert X*Q == Matrix([[8, -8], [12, 12], [12, 12]])
print('XQ =', X*Q)
sigma = 1
assert sigma > 0
D2 = Matrix(n, n, lambda i, j: (X[:, i]-X[:, j]).norm()**2)
neighbors = []
for i in range(n):
    order = sorted((D2[i, j], j) for j in range(n) if j != i)
    assert order[0][0] == order[1][0] == 4 < order[2][0]
    neighbors.append({j for _, j in order[:2]})
S = Matrix(n, n, lambda i, j: exp(-D2[i,j]/(2*sigma**2)) if i in neighbors[j] or j in neighbors[i] else 0)
D = diag(*(sum(S.row(i)) for i in range(n)))
assert D == 2*exp(-2)*eye(n)
B = D**(-Rational(1, 2))
L = B*(D-S)*B
assert L.is_positive_semidefinite and L*Q == zeros(n, c)

alpha = gamma = C = 1
beta, initial, r, tau = 18, 16, 2, Rational(1, 2)
k = symbols('k', integer=True, positive=True)
eps = 1/k
assert min(alpha, beta, gamma) > 0 and 0 < Rational(1, 2) <= C < 2
assert initial > 0 and r > 1 and 0 <= tau < 1 and eps.is_positive and limit(eps, k, oo) == 0
W = V = zeros(d, c)
F = zeros(n, c)
Y = U = -Q/4
H = -Q/2
assert all(0 <= x <= 1 for x in F) and H.T*H == eye(c)
lam = A1, A2, A3, A4 = -Q, X*Q, -Q, -2*Q
bounds = (2, 20, 1, 2)
for A, b in zip(lam, bounds):
    assert -oo < -b < b < oo and all(-b <= x <= b for x in A)
print('rho >=', initial, 'beta =', beta, 'box radii =', bounds)
t = symbols('t', nonnegative=True)
p = initial+t
Z = X*A1+A2+p*(X*(Y-U)+V)+C*W
assert Z == zeros(d, c) and (2*gamma+p+C).is_positive
W1 = zeros(d, c)  # positive diagonal shift of a Gram matrix

def shrink(M, threshold):
    rows = []
    for row in M.tolist():
        length = sqrt(sum(x*x for x in row))
        if (length-threshold).is_positive:
            rows.append([(x*(1-threshold/length)/(p+C)).cancel() for x in row])
        else:
            assert (length-threshold).is_nonpositive
            rows.append([0]*c)
    return Matrix(rows)

Nu = p*(Y-X.T*W1)+A1+C*U
Nv = p*W1-A2+C*V
assert Nu == -(p+5)*Q/4 and Nv == -X*Q
vmax = max(Nv.row(i).norm() for i in range(d))
assert vmax == 12*sqrt(2) < beta
print('max V numerator norm =', vmax)
U1, V1 = shrink(Nu, alpha), shrink(Nv, beta)
P = A4-A3-A1+p*(X.T*W1+U1+F+H)+C*Y
assert P == (3*p+C)*Y and (3*p+C).is_positive
assert (2*L+(3*p+C)*eye(n))*Y == P
Y1 = Y  # unique solution since L is positive semidefinite
Nf = p*Y1+A3+C*F
assert Nf == -(1+p/4)*Q and all(x.is_nonpositive for x in Nf)
F1 = zeros(n, c)
Nh = p*Y1-A4+C*H
s = Rational(3, 2)-p/4
assert Nh == s*Q and s.is_negative
assert (Nh.T*Nh).applyfunc(lambda x: x.expand()) == (4*s**2*eye(c)).applyfunc(lambda x: x.expand())
H1 = (Nh/(-2*s)).applyfunc(lambda x: x.cancel())
assert (W1, U1, V1, Y1, F1, H1) == (W, U, V, Y, F, H)
stop = (p*X*(Y-Y1+U1-U)+p*(V-V1)+C*(W-W1), p*(Y-Y1)+C*(U-U1),
        C*(V-V1), p*(F-F1+H-H1)+C*(Y-Y1), C*(F-F1), C*(H-H1))
assert all(M.is_zero_matrix for M in stop)
R = Y1-X.T*W1-U1, V1-W1, Y1-F1, H1-Y1
assert R == (zeros(n, c), zeros(d, c), -Q/4, -Q/4)
for A, b, residual in zip(lam, bounds, R):
    for old, new in zip(A, A+p*residual):
        assert old == new or (old == -b and (new+b).is_negative)
gap = max(abs(x) for M in R for x in M)
assert gap == Rational(1, 4) > tau*gap > 0
assert Y1 != F1 and Y1 != H1
normal = A3+p*R[2]
assert normal == -(1+p/4)*Q and all(x.is_nonpositive for x in normal)
scaled = normal.applyfunc(lambda x: limit(x/p, t, oo))
assert scaled == -Q/4 and limit(normal[0,0], t, oo) == -oo
print('gap =', gap, 'scaled normal limit =', scaled)
print('OK')
