from sympy import Matrix, Rational as Q, eye, ones, zeros, sqrt, prod, simplify, log, exp, Symbol, E

labels = [0] + [0]*6 + [1]*10
n = len(labels)
y1 = Matrix(labels)
y0 = ones(n, 1) - y1
Y = y0.row_join(y1)
X = Y/4
assert set(labels) == {0, 1} and Y*ones(2, 1) == ones(n, 1)
A = zeros(n)
for j in range(1, n):
    A[0,j] = A[j,0] = 1
d = A*ones(n, 1)
assert min(d) > 0 and A == A.T
B = Matrix(n, n, lambda i,j: A[i,j]/sqrt(d[i]*d[j]))
h = Matrix([sum(A[i,j] for j in range(n) if labels[i] != labels[j])/d[i] for i in range(n)])
assert h[0] == Q(5,8) and h[1:,:] == y1[1:,:]
print('nodes, leaves, class 1, h:', n, d[0], sum(y1), h.T)

# Rotate the nonconstant Walsh columns by a Householder reflection.
H = Matrix(16, 16, lambda i,j: (-1)**(int(i & j).bit_count()))/4
V = zeros(1,15).col_join(H[:,1:])
a = V.T*h
b = ones(15,1)/2
assert a.dot(a) == b.dot(b) == Q(15,4)
v = a-b
V = V*(eye(15)-2*v*v.T/v.dot(v))
u = ones(n,1)/4
u[0] = -1
U = (u/sqrt(2)).row_join(V)
u[0] = 1
U = U.row_join(u/sqrt(2))
lam = [-1]+[0]*15+[1]
assert U.T*U == eye(n) and B*U == U*Matrix.diag(*lam)
t = abs(U.T*h)
delta = U.T*(y1-y0)
eta = U.T*(X[:,1]-X[:,0])
T = t[0]
assert T == 15/(8*sqrt(2)) and 1 < T < 2
assert t[1:-1,:] == b and delta == Matrix([sqrt(2)]+[1]*15+[0]) and eta == delta/4
print('projection squared, t, delta:', a.dot(a), t.T, delta.T)

eps = Symbol('epsilon', positive=True)
w = (T-1)/15 + eps
assert 0 < w.subs(eps,0) < w.subs(eps,Q(1,16)) < Q(1,2)
print('epsilon upper endpoint:', Q(1,16))

def g(x):
    return x**2*(x-1)**2/8 + w*x**2*(x-2)**2

G = [g(Q(1-l)) for l in lam]
assert G == [Q(1,2)]+[w]*15+[0]
I = [i for i in range(n) if delta[i]*eta[i] != 0]
assert I == [i for i in range(n) if G[i] != 0] and len(I) == 16
# Each positive product increases with epsilon, so check the upper endpoint.
products = [G[i]*delta[i]*eta[i] for i in I]
assert all(p.is_positive for p in products)
assert max(p.subs(eps,Q(1,16)) for p in products) == Q(1,4)
m = min(delta[i]*eta[i] for i in I)
assert m == Q(1,4)
S = sum(G[i] for i in I)
P = prod(t[i] for i in I)
W = sum(G[i]*t[i] for i in I)/S
assert 0 < P == T/2**15 < 1
assert simplify(W-1+15*eps/(1+30*w)) == 0 and W.is_positive
assert W.subs(eps,0) == 1 and S.subs(eps,0) > 0
print('active, m, S, P=T/2^15, W:', len(I), m, S, P, W)
print('denominator factor:', 2*n/m)
assert 2*n/m == 136
cap = Q(1,4)+Q(217,2304)+1/(1+E)**2
assert 2*cap < 1
print('Eq. (29), doubled cap:', 2*cap)

e = Q(1,1024)
s = S.subs(eps,e)
r = log(P)/log(W.subs(eps,e))
assert 0 < W.subs(eps,e) < 1 and m*s < m*r
z = U*Matrix.diag(*(x.subs(eps,e) for x in G))*eta
err = 2*sum((1/(1+exp(x))-y)**2 for x,y in zip(z,y0))/n
rhs = 1-m*r/(2*n)
assert rhs < -7 < 0 <= err.evalf()
print('epsilon:', e, 'Eq. (30) after cancelling m:', s.evalf(), r.evalf())
print('Eq. (31) error, Eq. (5) RHS:', err.evalf(), rhs.evalf())
print('T=15/(8*sqrt(2)); pp. 18, 19, 20; Eqs. (18), (28), (29), (30), (31); 217/2304')
print(*(f'{float(x):.3f}' for x in (s, r, err, rhs)))
print('OK')
