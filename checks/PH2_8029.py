from sympy import Matrix, Rational, eye, ones, symbols, simplify, sqrt
from mpmath import mp

mp.dps = 32
V = range(4)
A = Matrix(4, 4, lambda i, j: int((i-j) % 4 in (1, 3)))
D = Matrix.diag(*(sum(A.row(i)) for i in V))
Id = eye(4)
P = (D + Id)**Rational(-1, 2) * (A + Id) * (D + Id)**Rational(-1, 2)
T = (Id + D.inv()*A)/2
u = ones(4, 1)
pi = u/4
assert D == 2*Id and P == (A+Id)/3 and T == Id/2+A/4
assert P == P.T and P*u == u and T*u == u and T.T*pi == pi
assert all(x >= 0 for x in T) and all(x > 0 for x in T**2)
assert T == T.T and all(T[i,i] > 0 for i in V)
spectrum = T.eigenvals()
assert spectrum[1] == 1
gap = 1-max(x for x in spectrum if x != 1)
assert gap == Rational(1,2)
f = Matrix([1,1,-1,-1])
assert A*f == 0*f and P*f == f/3
# q = 3^(-t); a common row scale cancels at each normalization.
q = symbols('q', positive=True)
H = u.row_join(q*f)/sqrt(1+q**2)
assert all(simplify(H.row(i).dot(H.row(i))) == 1 for i in V)
Y = P*H
for i in V:
    row = Y.row(i)
    assert (row/sqrt(row.dot(row))-H.subs(q,q/3).row(i)).applyfunc(simplify).is_zero_matrix
g = H.col(1)
assert pi.dot(g) == 0 and all(simplify(1-x*x).is_positive for x in g)
b = q**2/(1+q**2)
energy = simplify(g.dot((D-A)*g))
assert simplify(energy/b) == 8
scores = (g*g.T/b).applyfunc(simplify)
assert set(scores) == {-1,1}
probs = []
for K in (T, u*pi.T):
    rates = [sum(K[i,j] for j in V if scores[i,j] == 1) for i in V]
    assert len(set(rates)) == 1
    probs.append(pi.dot(Matrix(rates)))
p, r = probs
avg = (p+r)/2
assert (p,r,avg) == (Rational(3,4), Rational(1,2), Rational(5,8))
print('Theorem 3.3 (10); p. 19 (26), (29); gap', gap, 'energy', energy)
print('positive, negative, pooled:', p,r,avg)

def h(x):
    return -x*mp.log(x,2)-(1-x)*mp.log(1-x,2)

p,r,avg = map(mp.mpf, (p,r,avg))
info = h(avg)-(h(p)+h(r))/2
assert info > 0
print(f'noiseless: {float(info):.10f} bits')
# At t=1, integrate the two conditional Gaussian mixtures for (29).
b1 = b.subs(q,Rational(1,3))
print('score magnitude:', b1)
mu = mp.mpf(b1)

def integrand(y):
    plus, minus = mp.npdf(y,mu,1), mp.npdf(y,-mu,1)
    a = p*plus+(1-p)*minus
    c = r*plus+(1-r)*minus
    return (a*mp.log(2*a/(a+c),2)+c*mp.log(2*c/(a+c),2))/2

noisy = mp.quad(integrand, [-mp.inf,0,mp.inf])
assert 0 < noisy < info
print(f'noisy: {float(noisy):.10f} bits')
# A finite violation even for C=1; the symbolic energy tends to zero.
assert info > mp.mpf(energy.subs(q,Rational(1,3)**3))
print('OK')
