from fractions import Fraction as Q
from math import isqrt


def h(z):
    return z*z/2 if abs(z) <= 2 else 2*abs(z)-2


def dh(z):
    return max(-2, min(2, z))


def dot(u, v):
    return sum(x*y for x, y in zip(u, v, strict=True))


def root(x):
    r = Q(isqrt(x.numerator), isqrt(x.denominator))
    assert r*r == x
    return r


def show(label, *values):
    print(label, *values)


weights = ((Q(1,4), Q(1,2)), (Q(9,25), Q(27,100)))
centers = ((0, 1), (-2, -1))
B = H = 2
for w in weights:
    assert min(w) > 0 and max(w) <= Q(H,2)
    assert 4*dot(w,w) <= B**2
    show('weights, squared gradient bound, smoothness:', *w, 4*dot(w,w), max(w))
for z in (Q(-2), Q(2)):
    assert h(z) == 2*abs(z)-2 and dh(z) == z


def residual(i, W):
    return tuple(x-c for x,c in zip(W, centers[i]))


def F(W):
    return sum(dot(w, map(h, residual(i,W))) for i,w in enumerate(weights))


def grad(i, W):
    return tuple(a*dh(z) for a,z in zip(weights[i], residual(i,W)))


s = (1, 0)
assert dot(s,s) == 1


def project(v):
    return tuple(x*dot(s,v) for x in s)


def bar(v):
    return tuple(x-y for x,y in zip(v, project(v)))


assert all(bar(v)[0] == 0 for v in ((1,0), (0,1)))
W = (Q(-1), Q(0))
g1, g2 = (grad(i,W) for i in range(2))
u, v = bar(g1), bar(g2)
a, b = abs(u[1]), abs(v[1])
show('gradients:', *g1, *g2)
show('residual norms:', a,b)
gamma = lam2 = Q(1,2)
lam1 = Q(4,5)
assert 0 < gamma < 1 and 0 < lam2 < 1 and 0 < lam1 < 1
ratio = root(dot(project(g2),project(g2))/dot(g2,g2))
assert ratio >= lam1 and dot(g1,g2) < 0
show('Regime 2:', ratio, dot(g1,g2))
threshold = root(1-2*(2*b-a)/(gamma**2*a))
alpha = Q(1,16)  # K alpha for any horizon; alpha at K=1
assert lam1 >= threshold and 0 < alpha == gamma*a/(H*B) <= Q(1,H)
show('Theorem 3.4(1) lower bound, K alpha:', threshold, alpha)
star = tuple(dot(w,c)/sum(w) for w,c in zip(zip(*weights),zip(*centers)))
assert all(abs(z)<2 for i in range(2) for z in residual(i,star))
assert all(x+y == 0 for x,y in zip(grad(0,star),grad(1,star)))
gap = abs(W[0]-star[0])
assert gap > 0 and project(W) != project(star)
show('optimum and distance bound:', *star, gap)
next_W = tuple(x-alpha*y for x,y in zip(W,v))
assert project(next_W) == project(W) and F(next_W) > F(W)
show('first step:', *next_W, F(W), F(next_W))
assert dot(u,v) == -a*b < 0
show('inner product and norm product:', dot(u,v), a*b)
rhs = F(W)-(alpha/2-alpha**2*H/2)*b*b+alpha*a*a/2-alpha*a*b
assert F(next_W) > rhs
show('p. 13 Eq. (24) RHS:', rhs)
# L_1 with (9/25)h(x) in place of h(x)/4: the minimizer of F has P W* = P W^(0), and y still decreases.
weights = ((Q(9,25), Q(1,2)), weights[1])
assert max(weights[0]) <= Q(H,2) and 4*dot(weights[0],weights[0]) <= B**2
assert bar(grad(0,W)) == u and dot(grad(0,W),g2) < 0  # same a, b, gamma, lam1, alpha and regime
star = tuple(dot(w,c)/sum(w) for w,c in zip(zip(*weights),zip(*centers)))
assert all(abs(z)<2 for i in range(2) for z in residual(i,star))
assert all(x+y == 0 for x,y in zip(grad(0,star),grad(1,star)))
assert project(star) == project(W)
for K in range(1, 21):
    V = W
    for _ in range(K):
        next_V = tuple(x-alpha/K*y for x,y in zip(V,bar(grad(1,V))))
        assert next_V[0] == V[0] and next_V[1] < V[1] < star[1] and F(next_V) > F(V)
        V = next_V
show('L_1 with (9/25)h(x), weights and optimum:', *weights[0], *star)
print('OK')
