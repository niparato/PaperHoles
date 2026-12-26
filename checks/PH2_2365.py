from fractions import Fraction as F
from math import exp, log, log1p

print('Theorem 4.2, (13); (10); Appendix B pp. 14, 15, 16, (18), (22), (23), (24), (25)')
Y = (0, 1)
f = lambda y: y
c = lambda x, y: 0
eps = tau = 1
rho = log(2)
k = [exp(-c(0, y)/eps) for y in Y]
assert eps > 0 and rho > 0 and tau > 0
assert min(k) == max(k) == 1 and max(k)-min(k) == 0
assert max(Y)-min(Y) == 1 and max(abs(f(y)) for y in Y) <= 1
assert 0 < abs(f(1)-f(0)) <= 1
mu = (0, 0, 1)  # locations of the three atoms
s = (F(1, 3),)*3
h, eta, kap = F(1, 6), F(1, 4), F(1, 2)
assert 0 < h < min(s) and 0 < eta < 1 and 0 < kap < 1
I = range(3)
Q = (2, 0, 1)
R = [[F(1, 6)+F(j == Q[i], 2) for j in I] for i in I]
assert sorted(Q) == list(I) and all(sum(col) == 1 for col in zip(*R))
assert min(map(min, R)) > 0
assert all(R[i][j]-F(1, 6) == (1-kap)*(j == Q[i]) for i in I for j in I)
C = (0,)*3
b = (1,)
assert all(exp(-cost/tau) == 1 for cost in C)
assert sum(b) == 1 and len(b) == 1  # every draw is the only column


def T(w):
    assert sum(w) == 1 and min(w) > 0
    plan = w  # row constraints with one column
    assert (sum(plan),) == b
    z = tuple(sum(a*x for a, x in zip(row, plan)) for row in R)
    assert sum(z) == 1
    return z


def p(w):
    return sum(x for x, y in zip(w, mu) if y == 1)


def distance(w):
    return sum(abs(x-y) for x, y in zip(w, s))


assert T(s) == s and min(s) >= F(1, 3) > 0
w = tuple(x+h*d for x, d in zip(s, (1, -1, 0)))
t = T(w)
u = tuple((1-eta)*x+eta*y for x, y in zip(w, t))
assert min(u) > 0 and sum(u) == 1
assert distance(t) == (1-kap)*distance(w) and distance(u) <= (1-eta*kap)*distance(w)
coeff = tuple((x-y)/h for x, y in zip(u, s))
assert coeff == (F(3, 4), -F(5, 8), -F(1, 8))
print('h, eta, kappa, update coefficients:', h, eta, kap, *coeff)
E0, ET, E1 = [abs(p(v)-p(s)) for v in (w, t, u)]
assert E0 == 0 and ET == h/2 and E1 == h/8
assert E1 > (1-eta*kap)*E0 and ET > (1-kap)*E0
print('p*, p0, p1:', p(s), p(w), p(u), 'W1:', E0, ET, E1)


def value(a):
    # Tilted mass q solves KL(Ber(q)||Ber(a)) = log 2.
    assert 0 < a < F(1, 2) and log(2*a) < 0
    lo, hi = float(a), 1.0
    for _ in range(52):
        q = (lo+hi)/2
        kl = q*log(q/a)+(1-q)*log((1-q)/(1-a))
        if kl < rho:
            lo = q
        else:
            hi = q
    lam = 1/log(q*(1-a)/(a*(1-q)))
    assert lam > 0 and abs(kl-rho) < 1e-13
    v = lam*(rho+log1p(a*(exp(1/lam)-1)))
    assert abs(v-q) < 1e-13 and v < 1
    print('lambda, V:', lam, f'{v:.8f}')
    return v


vs, v0, v1 = map(value, (p(s), p(w), p(u)))
d0, d1 = abs(v0-vs), abs(v1-vs)
rhs = (1-eta*kap)*d0
assert d0 == 0 and v1 < vs and d1 > rhs
print('factor, gap, limiting RHS:', 1-eta*kap, f'{d1:.8f}', rhs)
# Repair: the weight distance contracts and bounds the gap, L = 3 eps B_f/(rho gamma)
gam, Bf = min(s), max(abs(f(y)) for y in Y)
L = 3*eps*Bf/(rho*gam)
assert distance(w) <= gam and distance(u) <= (1-eta*kap)*distance(w)
assert d0 <= L*distance(w) and d1 <= L*distance(u)
print('L, weight distances, bound on the gap:', L, distance(w), distance(u),
      L*(1-eta*kap)*distance(w))
print('OK')
