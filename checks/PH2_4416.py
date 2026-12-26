from itertools import combinations, product
from sympy import Matrix, Rational, S, exp, eye, integrate, limit, pi, prod, simplify, sqrt, symbols, zeros, oo

print('Theorem 4.4, section 4.3; Assumptions 3.1 and 3.2; B.4 (15), p. 17')
p, k, B, sigma = 3, 1, 1, 1
cube = list(product((-1, 1), repeat=p))
terms = [a for i in range(p+1) for a in combinations(range(p), i)]
chi = Matrix([[prod(x[j] for j in a) for a in terms] for x in cube])
f = Matrix([x[0] for x in cube])
coeff = chi.T*f/len(cube)
assert all(c == 0 for a, c in zip(terms, coeff) if len(a) > k)
K = sum(len(a) <= k for a in terms)
X, beta = chi[:, :K], coeff[:K, :]
assert K == p+1 and X*beta == f and beta.dot(beta) == B**2
I = eye(K)
half = Rational(1, 2)

def gram(d):
    weights = [prod(q if v == 1 else 1-q for q, v in zip(d, x)) for x in cube]
    assert simplify(sum(weights)-1) == 0
    M = X.T * Matrix.diag(*weights) * X
    return M.applyfunc(simplify)

q = symbols('q:3')
M = gram(q)
assert M.trace() == K and all(M[0,j+1] == 2*v-1 for j,v in enumerate(q))
d0 = [half]*p
P = gram(d0)
assert P == I
H = P+gram(d0)
assert H.trace()*H.inv().trace() == K**2  # equality in trace inequality
z = symbols('z', real=True)
density = exp(-z**2/(2*sigma**2))/(sigma*sqrt(2*pi))
assert integrate(density, (z,-oo,oo)) == 1 and integrate(z*density,(z,-oo,oo)) == 0
var = integrate(z**2*density,(z,-oo,oo))
assert var == sigma**2 and integrate(z**4*density,(z,-oo,oo)) == 3
abs_product = (2*integrate(z*density,(z,0,oo)))**2
assert abs_product == 2/pi

# E[bb^T | X1] = var*P. On each sign branch of G0*G1 the
# diagonal moments are unchanged, but the cross moment is signed.
def risk(H, second, past):
    inv = H.inv()
    return simplify((inv*(past+var*second)*inv).trace())

published = risk(H,I,var*P)
assert published == K*half
print('p, K, published:',p,K,published)
for sign in (-1,1):
    d = [half+sign*half/2]+d0[1:]
    assert all(0 < v < 1 for v in d)
    second = gram(d)
    C = zeros(K)
    C[0,1] = C[1,0] = sign
    assert second == I+C/2
    H = P+second
    past = var*P+abs_product*C
    for t in (1,-1):
        u = (I[:,0]+t*sign*I[:,1])/sqrt(2)
        assert H*u == (2+t*half)*u
        assert simplify((u.T*past*u)[0]-1-t*2/pi) == 0
        print('eigenvalue, squared projection mean:',(u.T*H*u)[0], simplify((u.T*past*u)[0]))
    actual = risk(H,second,past)
    lower = var*H.inv().trace()
    assert lower == published+S.One/15
    assert simplify(actual-lower+128/(225*pi)) == 0 and 0 < actual < published < lower
    print('d:', d, 'actual:',actual,'(15):',lower)
    print('excess over K/2 in (15):',lower-published,'shortfall:',lower-actual)
    print('gap:',(published-actual).expand(),'about', format(float(published-actual),'.8f'))

# Each additional unbiased coordinate contributes equally to both limits.
r = symbols('r', positive=True, integer=True)
dim = K+r
assert limit(k/(p+r), r, oo) == 0
delta = simplify(published-actual)
assert 0 < delta < published
ratio = (published+r/2)/(actual+r/2)
assert simplify(ratio-1-delta/(dim/2-delta)) == 0
# Clear positive denominators; the remaining product is positive.
assert simplify(
    (ratio-1-delta/dim)*dim*(dim/2-delta)-delta*(dim/2+delta)) == 0
assert limit((ratio-1)*dim**2, r, oo) == oo
print('limiting ratio:', ratio, 'saving:', delta)

# A realizable balanced design in both rounds, with Y1=X1*beta.
n = X.rows
H = 2*X.T*X/n
b = X.T*(f-X*beta)/sqrt(n)
assert n >= 2*K and (n*H).inv().trace() <= B**2/var
lhs = risk(H,X.T*X/n,b*b.T)
rhs = min(var*H.inv().trace(), n*beta.dot(beta))
assert lhs == K/4 < rhs == K/2
assert (H.inv()**2).eigenvals() == {Rational(1,4): K}
assert lhs + K*Rational(1,4) == rhs  # strict violation throughout ||b||^2 < K
print('balanced n, conditional loss at zero, proposed lower bound:',n,lhs,rhs)
print('OK')
