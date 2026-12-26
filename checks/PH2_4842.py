from sympy import Matrix, Rational, exp, eye, log, ones, sqrt, zeros, simplify, symbols, expand

K, n, d = 4, 1, 5
N = n*K
g = Rational(1, 8)
lb = Rational(1, 2)
t = log(3)
u = ones(K, 1)
Y = eye(K)
assert d > K and d >= K-1 and g > 0 and lb > 0
assert Y.shape == (K, N) and Y*ones(N, 1) == n*u
Q = u*u.T/K
P = eye(K)-Q
R = P-Q
assert R.T*R == eye(K) and P.rank() == K-1
assert 2*t-1 > 0
W = (sqrt(2*t)*P + sqrt(2*t-1)*Q).row_join(zeros(K, 1))
H = W.T*R
b = u/4
assert W.shape == (K, d) and H.shape == (d, N) and b.shape == (K, 1)
M = (W*H).expand()
assert M == (2*t*P-(2*t-1)*Q).expand()
L = (M-b*u.T).expand()
assert L == 2*t*R
S = 2*Y-ones(K, N)
assert L == t*S
G = Matrix(K, N, lambda i,j: -S[i,j]/(N*(1+exp(S[i,j]*L[i,j]))))
assert G == -g*R and G*u == lb*b
print('Theorem 3.2 (7)-(11); BCE terms:', len(L), 'gradient:', G[0,0], G[0,1])


def sq(A):
    return sum(x*x for x in A)


def penalty(X, Z, a):
    return g*(sq(X)+sq(Z))/2 + lb*sq(a)/2


def objective(X, Z, a):
    logits = (X*Z-a*u.T).expand()
    return sum(log(1+exp(-s*x)) for s, x in zip(S, logits))/N + penalty(X, Z, a)


def variables(name, m, r):
    return Matrix(m, r, symbols(f'{name}0:{m*r}'))


X, Z, a = variables('x', K, d), variables('z', d, N), variables('a', K, 1)
tangent = (G.T*(X*Z-a*u.T-L)).trace() + penalty(X, Z, a) - penalty(W, H, b)
assert expand(tangent-g*sq(X.T*R-Z)/2-lb*sq(a-b)/2) == 0
mean = (H*u/K).expand()
assert mean == -sqrt(2*t-1)*u.col_join(zeros(1, 1))/4
assert mean != zeros(d, 1) and H != W.T
assert M.rank() == (W*W.T).expand().rank() == K > P.rank()
print('Mean:', mean.T, 'rank:', M.rank())

F = objective(W, H, b)
other = objective(-W, -H, b)
mid = objective(0*W, 0*H, b)
assert simplify(other-F) == 0 and -b*u.T != L
assert mid > (F+other)/2
print('Theorem C.3 p. 25: endpoints', F.evalf(6), 'midpoint', mid.evalf(6))

# Lemma C.6: right side of (102) at c1 = 5, c2 = 3, rho = ||W||_F^2.
# (112) is applied with c4 = -sqrt(lW/(n lH)) < 0 from (130) although its factor is positive here.
c1, c2 = 5, 3
rho = sq(W).expand()
assert rho == 8*t-1 and (K-1)*(1+c1) > 1+c2
C = (Rational(c1, 1+c1)*log(Rational(1+c1, c1)) + log(1+c1)/(1+c1)
     + Rational(K-1, 1+c2)*(c2*log(Rational(1+c2, c2)) + log(1+c2)))
bound = ((g-(Rational(1, N*(1+c2))+Rational(1, N*(1+c1)))*sqrt(n*g/g))*rho
         - (Rational(K-1, 1+c2)-Rational(1, 1+c1))**2/(2*K*lb) + C)
assert bound > F
print('Lemma C.6, (112) with (130): right side of (102)', bound.evalf(4), '> F', F.evalf(4))

# Repair, in the sense of (28), (29), (38): the centred vectors of the example.
Wc, Hc = P*W, H*P
assert (Hc-sqrt(g/(n*g))*Wc.T).expand() == zeros(d, N)
assert (Wc*Wc.T).expand() == 2*t*P
assert lb*b[0] == sqrt(n*g*g)
print('Centred as in (28), (29), (38): relation and simplex ETF hold; lambda_b b* =', lb*b[0])

# Repair, general algebra: G = -p/N for the sample's class and q/N for the others.
# H = -W^T G/lH and W = -G H^T/lW give the relation, and with lb b* = ((K-1)q-p)/K also
# mean(w) = (lb b*)^2/(n lW lH) mean(w), so mean(w) = 0 if lb |b*| < sqrt(n lW lH), and then (7)-(12).
lw, lh, p, q = symbols('lw lh p q', positive=True)
for k, m in ((2, 1), (3, 2), (4, 3), (5, 2)):
    r, dim = k*m, k+1
    G1 = Matrix(k, r, lambda i, j: (-p if j//m == i else q)/r)
    V = variables('v', k, dim)
    H1 = -V.T*G1/lh
    V1 = -G1*H1.T/lw
    cen = eye(k)-ones(k, k)/k
    hk = Matrix(dim, k, lambda i, j: H1[i, j*m])
    assert all(H1[i, j] == hk[i, j//m] for i in range(dim) for j in range(r))
    s = (p+q)/(r*lh)
    assert (hk*cen-s*(cen*V).T).expand() == zeros(dim, k)
    assert (cen*V1-m*lh/lw*s**2*cen*V).expand() == zeros(k, dim)
    beta = expand((G1*ones(r, 1))[0])
    assert expand(beta-((k-1)*q-p)/k) == 0
    assert (ones(1, k)*(V1-beta**2/(m*lw*lh)*V)).expand() == zeros(1, dim)
print('Centred relation and mean equation for (7)-(12): algebra holds')
print('OK')
