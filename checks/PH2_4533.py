from fractions import Fraction as Q
from math import isqrt
from decimal import Decimal


def root(x):
    r = Q(isqrt(x.numerator), isqrt(x.denominator))
    assert r * r == x
    return r


def norm(v):
    return root(sum(x*x for x in v))


def show(name, x):
    d = Decimal(x.numerator) / Decimal(x.denominator)
    assert Q(d) == x
    print(name, d)


n = 100
K = [[int(i == j) for j in range(n)] for i in range(n)]
# The columns are the standard basis, hence orthonormal and independent.
assert all(row[i] == 1 and sum(map(abs, row)) == 1 for i, row in enumerate(K))
w = [1]*(n//2) + [-1]*(n//2)
sigma = 1
a = Q('0.01')
f = [a*t for t in w]
y = [x + sigma*t for x, t in zip(f, w)]
R = norm(f)
assert len(w) == n and sum(w) == 0 and norm(w)**2 == n
assert R == Q('0.1') and sigma > 0
print('n', n, 'of each sign', w.count(1))
show('a', a)
show('R', R)
# Cauchy-Schwarz maximizers for the two balls in (10).
print('Eq. (10)')
unit = [t/norm(w) for t in w]
assert norm(unit) == 1

def corr(g):
    return sum(t*x for t, x in zip(w, g))/Q(n)


gamma = corr(unit)
beta = corr(w)
assert gamma == norm(w)/n and beta == norm(w)/root(n)
delta = gamma/2
assert delta > 0
show('gamma', gamma)
show('beta', beta)
show('delta', delta)
T = y[0]*w[0]
assert T > 0 and all(t*x == T for t, x in zip(w, y))
c = delta*root(n)
# Slopes of |T-s| + c|s| on the intervals cut by 0 and T.
assert -1-c < 0 and -1+c < 0 < 1+c
show('scalar penalty', c)
show('minimizer', T)
h = [T*t for t in w]
assert h == y


def loss(g):
    p = delta*norm(g)
    return sum((abs(b-x)+p)**2 for b, x in zip(y, g))/n


assert loss(h) == (abs(T-T)+c*abs(T))**2
err = [x-z for x, z in zip(h, f)]
E = norm(err)**2/n
Bg = 4*(2*sigma*R/delta + R**2)*(delta+gamma)**2
Bb = 4*sigma*delta*R + 10*delta**2*R**2 + 16*sigma**2*beta**2
print('beta coefficients: 10, 16')
assert Bg < E < Bb and E == 1
show('risk', E)
show('gamma bound', Bg)
show('beta bound', Bb)
show('gap', E-min(Bg, Bb))
A = delta*norm(h)
B = (delta+gamma)*R
assert A > B
print('Proposition 6, p. 19')
show('S.5 left', A)
show('S.5 right', B)
res = sum(abs(b-x) for b, x in zip(y, h))/n
upper = root(E)+sigma
factor = delta*(R-norm(h))
assert res < upper and factor < 0
rhs = sigma*gamma*norm(err) + A*root(E) + (upper+A)*factor
assert rhs < E
show('residual mean', res)
show('residual upper bound', upper)
show('factor', factor)
show('page 19 final RHS', rhs)
# Repair: the expansion of L(fhat) <= L(f*), then the same data at delta = 2 gamma/m.
m = sum(map(abs, w))/Q(n)
assert (loss(h)-loss(f) == E + 2*delta*norm(h)*res + (delta*norm(h))**2
        - 2*sigma*corr(err) - 2*sigma*delta*m*R - (delta*R)**2 <= 0)
assert (E + 2*delta*norm(h)*res + (delta*norm(h))**2
        <= 2*sigma*gamma*(norm(h)+R) + 2*sigma*delta*m*R + (delta*R)**2)
delta = 2*gamma/m
assert delta*root(n) > 1  # |T-s| + c|s| with c > 1 is smallest at s = 0, so fhat = 0
E = norm(f)**2/n
bound = 6*m*sigma*delta*R + 2*(delta*R)**2
Bg = 4*(2*sigma*R/delta + R**2)*(delta+gamma)**2
Bb = 4*sigma*delta*R + 10*delta**2*R**2 + 16*sigma**2*beta**2
print('With the condition of the repair')
show('m', m)
show('delta', delta)
show('risk', E)
show('6 m sigma delta R + 2 delta^2 R^2', bound)
show('gamma bound', Bg)
assert loss([Q(0)]*n) < loss(h) and E <= bound <= Bg and E <= Bb
print('OK')
