from fractions import Fraction as Q
from itertools import product

bits = range(2)
cells = list(product(bits, repeat=2))
half = Q(1, 2)
eps = Q(1, 4)
# Independent fair assignments, independent of the two independent N(0,1) errors.
p = {(s, t): half * half for s, t in cells}
ps = [sum(p[s, t] for t in bits) for s in bits]
pt = [sum(p[s, t] for s in bits) for t in bits]
assert sum(p.values()) == 1 and eps < ps[0] < 1 - eps
assert all(p[s, t] == ps[s] * pt[t] > 0 for s, t in cells)
assert all(eps < p[s, t] / ps[s] < 1 - eps for s, t in cells)
# Joint potential outcome law: mean vector and loadings on (G,D).
# Equal Gaussian laws across assignments give A.1 and A.4.
laws = {}
for cell in cells:
    laws[cell] = tuple((1 + 2*t, 1-s, s) for s, t in cells)
assert len(set(laws.values())) == 1
observed = [laws[cell][i] for i, cell in enumerate(cells)]
m = [mu for mu, _, _ in observed]
var = [g*g + d*d for _, g, d in observed]
assert var == [1]*4 and list(p.values()) == [eps]*4
a, b, c, d = m
alpha, beta = 1, 0
assert all(m[t] == alpha*m[t+2] + beta for t in bits)
theta = b-a
assert theta == d-c == 2
mt = [p[s, 1]/ps[s] for s in bits]
mv = [sum(p[s, t]*m[2*s+t] for t in bits)/ps[s] for s in bits]
# Integrate over the normal residual via its first two moments.
info = 0
velocity = []
for i, (s, t) in enumerate(cells):
    z = t-mt[s]
    assert m[i]-mv[s] == theta*z/(alpha if s else 1)
    if s == 0:
        info += p[s, t]*var[i]*(z/var[i])**2
    # p. 18: coefficient of the residual in the proposed alpha score.
    coeff = -s*alpha/(alpha**2*var[i]) * (theta*z/alpha)
    velocity.append(var[i]*coeff)
assert info == Q(1, 8)
bound = 1/info


def F(a, b, c, d):
    return a*d-b*c


def estimate(a, b, c, d):
    return b-a + Q(F(a, b, c, d), 5)


assert F(*m) == 0 and estimate(*m) == theta
# Unit differences are exact partial derivatives for multiaffine functions.
def gradient(f):
    return [f(*(x + (i == j) for j, x in enumerate(m))) - f(*m) for i in range(4)]


w = gradient(F)
h = gradient(estimate)
assert w == [3, -1, -3, 1] and [5*x for x in h] == [-2, 4, -3, 1]
diag = [v/p[cell] for cell, v in zip(cells, var)]
assert diag == [4]*4 and sum(diag[:2]) == bound == 8
av = sum(v*x*x for v, x in zip(diag, h))
assert av == Q(24, 5) < bound and bound-av == Q(16, 5)
change = sum(x*y for x, y in zip(w, velocity))
assert velocity == [0, 0, 1, -1] and change == -4 != 0
print('means', m, 'theta', theta, 'information', info, 'bound', bound)
print('gradient times 5', *[5*x for x in h], 'variance', av, 'gain', bound-av)
print('p. 18 alpha score: mean derivatives', *velocity, 'F derivative', change, 'required', 0)
print('OK')
