from fractions import Fraction as F
from itertools import product
from math import isqrt


def norm2(v):
    return sum(z*z for z in v)


def root(q):
    r = F(isqrt(q.numerator), isqrt(q.denominator))
    assert r*r == q
    return r


def h(w, x):
    return tuple(x*z for z in w)


def diff(a, b):
    return tuple(u-v for u, v in zip(a, b))


def loss(w, x, y):
    return norm2(diff(h(w, x), y))


def grad(w, x, y):
    return h(diff(h(w, x), y), 2*x)


X = (1, -1)
e1, e2 = Y = ((1, 0), (0, 1))
pi = F(1, 2)
w0 = (F(1, 2), 0)
W = ((F(1, 4), F(9, 8)), (F(-1, 16), F(1, 16)))
r = F(3, 4)
d = len(W)
assert 0 < pi < 1
assert all(a <= z <= b for (a,b), z in zip(W, w0))
assert all(a <= z <= b for (a,b), z in zip(W, e1))
# Squared distance is convex; the label loss differences are affine.
vertices = list(product(*W))
assert max(norm2(diff(w, w0)) for w in vertices) < r*r
for w in vertices:
    for x, y in zip(X, Y):
        assert loss(w, x, y) < loss(w, x, Y[1-Y.index(y)])
# Hessian is 2*x**2 times the identity. Loss is a sum of squares.
beta = max(2*x*x for x in X)
assert all(2*x*x == beta for x in X)
b = root(max(norm2(grad(w0,x,y)) for x,y in product(X,Y)))
B = max(loss(w0,x,y) for x,y in product(X,Y))
R = loss(e1, 1, e1)
assert R == 0 and (d, beta, b, B) == (2, 2, 3, F(9,4))
print('Theorem 3 p. 17; Step 4 p. 19 Eq. (11)')
print('W', *[str(z) for pair in W for z in pair], 'd beta b B R', d,beta,b,B,R)

gamma, xi, eta = 1, F(7,5), F(3,4)
assert gamma > R and 0 < eta < 1
for w in vertices:
    g, out = (grad(w,x,y) for x,y in zip(X,Y))
    wild = tuple((1-pi)*u + pi*v for u,v in zip(g,out))
    assert g == h(diff(w,e1),2) and wild == (2*w[0]-1,2*w[1]+1)
    gap = diff(g,wild)
    assert gap == (-1,-1) and norm2(gap) > xi**2
Delta = (1-eta)**2*xi**2 - 8*beta*R
D = F('0.98')*eta**2*xi**2 - 8*beta*R
assert Delta == F(49,400) > 0 and D == F('1.08045') > pi
print('gap squared', norm2(gap), 'Delta', Delta, '0.98 coefficient gives D', D, f'{D:.5f}')
M = beta*r*r+b*r+B
Mp = 2*(beta*r+b)**2
Mt = beta*M
scale = Mt+M*(r+1)*d
n_scale = scale/(eta**2*Delta) + M*M*d/(gamma-R)**2
m_scale = scale/(eta**2*xi**2)
assert n_scale > 0 and m_scale > 0
print('M Mprime Mtilde sample scales', M,Mp,Mt,n_scale,m_scale)
alpha, t, T = F(1,8), 3, F(1,40)
q = 1-2*alpha
assert 0 < q < 1
w = w0
for j in range(t+1):
    v = diff(w,h(grad(w,1,e1),alpha))
    assert v == (1-F(1,2)*q**(j+1),0)
    scores = [root(norm2(diff(h(v,x),h(w,x)))) for x in X]
    assert scores == [alpha*q**j]*2
    w = v
cap = (root(Mp/2)+1)/(2*t)
assert 0 < T < F(9,10)*cap and T < min(scores) <= max(scores) <= cap
print('q scores T cap',q,*scores,T,cap)
den = 1-T*(2*t*alpha-1)**2/2
assert scores[0] == F(27,512) and cap == F(11,12)
assert den == F(1279,1280) > 0
main = max(0,1-D/pi)/den
print('denominator and main term',den,main)
print('radicand coefficients',d/pi**2,max(d,D**2/pi**2)/(pi**2*(1-pi)))
# Every nonempty OOD subsample consists of copies of the second point.
err = int(scores[1] >= T)
step4 = int(scores[1] <= T)
assert step4 == 0 and err == 1 and err > main == 0
# For any m >= 1 the all-ID probability (1-pi)**m is at most 1-pi.
confidence = F(9,10)
assert 1-pi < confidence
print('Eq. (11) fraction, ERR, success cap, required',step4,err,1-pi,confidence)
# Eq. (12) claims P(tau < T) >= (Delta(n,m)-s)/(1-s) with s = 1-den; Delta(n,m) tends to D/pi as n,m grow.
s = 1-den
below = int(scores[1] < T)
limit = (D/pi-s)/(1-s)
assert below == 0 and limit > 2
print('Eq. (12) fraction below T, limit of the right side',below,f'{float(limit):.5f}')
print('OK')
