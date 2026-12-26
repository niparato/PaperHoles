from fractions import Fraction as Q
from math import pi

C = range(103)
a, b, *D = C
v = [(1, 0), (Q(3, 5), Q(4, 5))] + [(0, 1)] * len(D)
f = [0, -Q(2, 25)] + [-Q(1, 10)] * len(D)
c = [-Q(1, 2000) if x in (a, b) else Q(1, 2000) for x in C]
rho = 1 - Q(1, 10**8)
Bf, Bc = Q(101, 1000), Q(1, 100)
print('Theorem 3.3, Assumption 3.2, (10) p. 5; (44) p. 23')
print(len(C), 'points through', C[-1], 'D size', len(D), 'rho = 1 - 10^-8 =', rho)
print('f, c:', [(str(f[x]), str(c[x])) for x in (a, b, D[0])], 'bounds:', Bf, Bc)


def k(x, y):
    return rho * sum(i*j for i, j in zip(v[x], v[y])) + (1-rho)*(x == y)


assert 0 < rho < 1  # positive diagonal plus a Gram matrix; constraint kernel is I
assert all(k(x, x) == 1 and all(abs(k(x, y)) <= 1 for y in C) for x in C)
assert all(f[x] == -Q(1, 10)*v[x][1] for x in C)
assert Q(1, 10)**2/rho < Bf**2 and sum(z*z for z in c) < Bc**2
feasible = [x for x in C if c[x] <= 0]
assert feasible == [a, b] and min(feasible, key=f.__getitem__) == b

# Bound phi(0) using 25/8 < pi < 22/7. Integrate tau'=Phi and Phi'=phi.
lo, hi = Q('0.39'), Q('0.4')
assert Q(25, 8) < pi < Q(22, 7)
assert lo**2 < 1/(2*Q(22, 7)) and hi**2 >= 1/(2*Q(25, 8))
p = Q('0.49')
assert lo > Bf and (hi+Bf)/(lo-Bf) < 2 and Q(1, 2)-hi*Bc > p
assert 2/p < 5
print('density bounds', float(lo), float(hi), 'probability lower bound', float(p))


def posterior(x, j):
    # Solve K w = k_X(x) on a and j exchangeable observations.
    u = k(a, x)
    if not j:
        return u*f[a], 1-u*u
    d = D[0]
    w = k(d, x)/(1+(j-1)*rho)
    return u*f[a]+j*w*f[d], 1-u*u-j*w*k(d, x)


t = 100
indices = range(t//2-1, t+1)
s = Q(1, 5000)
print('t =', t, 't-2 =', t-2, 'indices', indices.start, 'through', t, 'sigma <', s)
seen = [a]
inc = f[a]
for j, d in enumerate(D):
    i = len(seen)
    assert d not in seen and b not in seen and c[d] > 0
    # All unseen constraints are independent N(0,1); observed CEI is zero.
    assert all(c[x] > 0 or f[x] >= inc for x in seen)
    md, vd = posterior(d, j)
    mb, vb = posterior(b, j)
    if not j:
        assert inc == md == mb == 0 and 0 < vb == 1-Q(9, 25)*rho**2 < vd == 1
    else:
        R = rho*j/(1+(j-1)*rho)
        assert rho <= R <= 1 and md == -R/10 and mb == -Q(2, 25)*R
        assert vd == 1-rho*R and vb == 1-Q(9, 25)*rho**2-Q(16, 25)*rho*R
        assert 0 < min(vd, vb) <= max(vd, vb) <= 1-rho**2 < s*s
        assert inc-md >= rho/10 > Q(2, 25)+s >= max(inc-mb, 0)+s
    if i == t:
        regret = inc - min(f[x] for x in feasible)
    seen.append(d)
    new = min(f[x] for x in seen if c[x] <= 0)
    if i in indices:
        assert new-f[d] == Q(1, 10) > 0
        assert inc-md > inc-new+Bf*s
    inc = new

assert len(seen) > t and regret == Q(2, 25)
upper = 5*(4*Bf/(t-2)+(hi+Bf)*s)
assert upper < Q('0.022') and regret-upper > Q('0.058')
print('variance coefficients', Q(3, 5)**2, Q(4, 5)**2)
print('regret', regret, 'RHS <', upper, '< 0.022; gap > 0.058')
print('(44): dropped term', new-f[d], 'LHS >=', rho/10, 'RHS <', Bf*s)
print('OK')
