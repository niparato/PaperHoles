from random import Random

from sympy import Matrix, Rational, diag, eye, zeros, symbols, kronecker_product

print('Theorem 3.4 (p. 6), (13); Appendix B.4 (pp. 29-30), (35), (36), (41), (42), (43), (46), (47)')
u, v = 0, 1
A = Matrix([[0, 1], [1, 0]])
I = eye(2)
assert A == A.T and A**2 == I and A[u, v] == 1 and A.trace() == 0
N = max(map(sum, A.tolist()))
weight = 1
assert weight > 0
L = -weight*A
for i in range(2):
    L[i, i] += sum(weight*A[:, i])
assert L == I - A
W, WF, WV = 1, 1, 0
w = max(abs(W), abs(WF), abs(WV), 1)
D, k = 1, 2
assert 0 <= D <= k and 2*abs(D) <= k
X0 = Matrix([1, 0])
V0 = X0*WV
d = X0.cols
assert X0.rows == A.rows and V0 == zeros(2, 1) and w == d == N == 1
assert kronecker_product(Matrix([D, D]), V0).rows == 4 != V0.rows
assert -L*W + I*WF == A


def step(X, V, h):
    F = X*WF
    Vnext = V - h*(L*X*W + D*V - F)
    return X + h*Vnext, Vnext


def matrices(h, N, k, A):
    """B of (13) and G of (35)."""
    B = (1 + h + h**2*(N+k+1))*eye(A.rows) + h**2*A
    G = (1 + h*(N+k+1))*eye(A.rows) + h*A
    return B, G


t = symbols('h', positive=True)
h = Rational(1, 10)
X1, V1 = step(X0, V0, t)
X2, V2 = step(X1, V1, t)
assert X1 == Matrix([1, t**2]) and V1 == Matrix([0, t])
assert (X2[v] - (3-t)*t**2).expand() == 0
B, G = matrices(t, N, k, A)
assert ((B**2)[v, u] - 2*(1+t+4*t**2)*t**2).expand() == 0
actual = abs(X2[v].subs(t, h))
upper = (w*d)**2*(B**2)[v, u].subs(t, h)
assert actual > upper
print('h =', h, 'sensitivity =', actual, 'bound =', upper, 'gap =', actual-upper)

# The step from layer 1 to layer 2 in the proof, entry (v, u); here w = d = 1.
assert I[v, u]*(1 + t*V1[v]) == 0 < X1[v].subs(t, h)          # (36) fails
assert I[v, u]*(X1[v] + t*V2[v]) == 0 < actual                # (41) fails
dvdx, dvdv = -t*L*W + t*WF*I, (1-t*D)*I                       # both have no negative entry at h = 1/10
rhs42 = (X1 + t*dvdx*X1 + t*dvdv*V1)[v].subs(t, h)
rhs46 = (B + t*(t*(N+1)*I + t*A)*B + t*(1+t*k)*G)[v, u].subs(t, h)
rhs47 = (B + t*G*B)[v, u].subs(t, h)
assert actual <= rhs42 and rhs47 < actual < rhs46
print('right side of (46) =', rhs46, ' right side of (47) =', rhs47)

# The term lost between (46) and (47), for symbolic N and k.
Ns, ks = symbols('N k', positive=True)
B, G = matrices(t, Ns, ks, A)
assert (B - I - t*G).expand() == zeros(2)
for layers in range(1, 6):
    rest = t*(1+t*ks)*(G**layers - B**layers) - layers*t**2*((Ns+ks)*I + A)
    assert all(entry.expand().coeff(t, power) == 0 for entry in rest for power in range(3))


def at_most(P, Q):
    return all(x <= y for x, y in zip(P, Q))


def norms(J, n, d):
    """The norm of p. 29 for each d x d block: sum over beta, maximum over alpha."""
    return Matrix(n, n, lambda i, j: max(sum(abs(J[i*d+a, j*d+b]) for b in range(d)) for a in range(d)))


def test_inequalities(rng):
    """Differentiates (7) for random weights and D(X) = (X M + shift)^2, entrywise, and tests both inequalities."""
    def draw(rows, cols, size):
        return Matrix(rows, cols, lambda i, j: size*Rational(rng.randint(-4, 4), 4))

    n, d = rng.randint(2, 4), rng.randint(1, 3)
    A = zeros(n)
    A[0, 1] = A[1, 0] = 1
    for i in range(2, n):
        for j in range(i):
            A[i, j] = A[j, i] = rng.randint(0, 1)
    N = max(sum(A[i, :]) for i in range(n))
    a = A.applyfunc(lambda e: e*Rational(rng.randint(1, 4), 4))                   # edge weights at most one
    L = diag(*[sum(a[i, :]) for i in range(n)]) - a
    W, WF, WV = (draw(d, d, 2) for _ in range(3))
    c = d*max([abs(e) for matrix in (W, WF, WV) for e in matrix] + [1])           # w d
    S = (N+1)*eye(n) + A
    M, shift = draw(d, d, 2*rng.randint(0, 1)), draw(n, d, 1)                     # M = 0: D does not depend on X
    h = rng.choice([Rational(1, 10), Rational(1, 2), Rational(1)])
    X = draw(n, d, 2)
    V = X*WV
    JX, JV = eye(n*d), kronecker_product(eye(n), WV.T)
    p, q = norms(JX, n, d), norms(JV, n, d)
    assert p == eye(n) and at_most(q, c*eye(n))
    for _ in range(3):
        Y = X*M + shift
        D = Y.multiply_elementwise(Y)
        dD = diag(*[diag(*(2*V[i, :].multiply_elementwise(Y[i, :])))*M.T for i in range(n)])      # diag(v) dD/dx
        k, extra = max(D), max(norms(dD, n, d))                                                   # k and k'
        JV = (eye(n*d) - h*diag(*D))*JV + h*(kronecker_product(eye(n), WF.T) - kronecker_product(L, W.T) - dD)*JX
        JX = JX + h*JV
        V = V - h*(L*X*W + D.multiply_elementwise(V) - X*WF)
        X = X + h*V
        before, q = (p, q), norms(JV, n, d)
        p = norms(JX, n, d)
        assert at_most(q, (1+h*k)*before[1] + h*(c*S + extra*eye(n))*before[0]) and at_most(p, before[0] + h*q)
        if extra == 0 and h*k <= 2:
            assert at_most(q, before[1] + h*c*S*before[0])


rng = Random(1)
for _ in range(150):
    test_inequalities(rng)
print('inequalities for p and q: hold in 3 layers of 150 random systems')


def largest(factor, h, c, S, extra):
    """Largest p and q in layers 1 to 5: equality in both inequalities, with the given factor of q in the first."""
    one = eye(S.rows)
    p, q = one, c*one
    for layer in range(1, 6):
        q = factor*q + h*(c*S + extra*one)*p
        p = p + h*q
        yield layer, p, q


# The two inductions of the repair, on an edge, a path and a star.
for links in ([(0, 1)], [(0, 1), (1, 2)], [(0, 1), (0, 2), (0, 3)]):
    A = zeros(len(links)+1)
    for i, j in links:
        A[i, j] = A[j, i] = 1
    N = max(sum(A[i, :]) for i in range(A.rows))
    S = (N+1)*eye(A.rows) + A
    for h in (Rational(1, 10), Rational(1, 2), Rational(3, 4), Rational(2)):
        for k in (0, 1, 20):
            for c in (1, Rational(3, 2), 2, 5):
                for extra in (0, 3):
                    G = matrices(h, N, k+extra, A)[1]
                    R = G if h*(N+k+extra+1) <= N+k+extra else (1+h)*G
                    assert all(at_most(p, c**layer*R**layer) and at_most(q, c**layer*R**layer)
                               for layer, p, q in largest(1+h*k, h, c, S, extra))
                if h*k <= 2 and c >= 2:
                    B = matrices(h, N, k, A)[0]
                    assert all(at_most(p, c**layer*B**layer) and at_most(h*q, c**layer*B**layer)
                               for layer, p, q in largest(1, h, c, S, 0))
print('bound with R, and (13) for w d >= 2 and h k <= 2: hold for the largest p and q in 5 layers')
print('OK')
