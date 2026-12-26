from fractions import Fraction as F
from itertools import permutations, product
from math import comb, factorial

import sympy as sp

print('Theorem 3.5 (7), Definitions 3.1, 3.3, 3.4; p. 12 (15)-(21), (23)')
P = (F(11, 20), F(9, 20))
h = F(1, 2)
gamma = (h, h)
lam = 1
items = (0, 1)
users = ((1, 0), (0, 1))
assert min(P + gamma) > 0 and sum(P) == sum(gamma) == 1 and lam > 0
c = [[abs(items[x.index(1)] - items[y.index(1)]) for y in users] for x in users]
k = [[int(i == j) for j in items] for i in items]
for i, j, l in product(items, repeat=3):
    assert c[i][j] == (i != j) and c[i][j] <= c[i][l] + c[l][j]
assert k == [[1, 0], [0, 1]]
contrast = (1, -1)
slope2 = lam**2 * sum(contrast[i]*k[i][j]*contrast[j] for i,j in product(items, repeat=2))
assert slope2 > 1
print('P', *P, 'gamma', *gamma, 'penalty slope sqrt', slope2)

# a,b are joint masses moving from first to second and vice versa.
# t-u=a-b; mismatch minus |a-b| is twice the smaller flow.
# Check the maximal matching on both linear pieces, including absent rows.
def match(t):
    a, b = max(t-h, 0), max(h-t, 0)
    return ((t-a, a), (b, 1-t-b))

for D in permutations(items):
    assert tuple(gamma[D.index(i)] for i in items) == gamma
    for t in (F(0), h, F(1)):
        joint = match(t)
        assert min(map(min, joint)) >= 0 and tuple(map(sum, joint)) == (t, 1-t)
        assert all(sum(row[D[z]] for row in joint) == gamma[z] for z in items)
        assert sum(row[j]*c[i][j] for i,row in enumerate(joint) for j in items) == abs(t-h)

# P_i >= min(P) * empirical_i for every frequency (check endpoints).
assert all(P[i] >= min(P)*w for i,w in product(items,(0,1)))
lo = min(P)*h
hi = 1-lo
assert 0 < lo < h < hi
# Strict lower bounds on exp(x) from its positive Taylor terms.
def lower_exp(x):
    return sum(x**i/factorial(i) for i in range(6))

ratio = (P[0]/h)/(P[1]/h)
assert 1 < ratio < lower_exp(1)
assert h/lo < lower_exp(F(4,5)) and hi/h < lower_exp(h)
norm2 = F(4,5)**2 + h**2
assert norm2 < 1
print('log argument', ratio, 'Q range', lo, hi, 'norm squared below', norm2)

# TV and W on two points: the excess mass must cross at unit cost.
p = P[0]
tv = sum(abs(x-y) for x,y in zip(P,gamma))/2
W = sum(match(p)[i][j]*c[i][j] for i,j in product(items, repeat=2))
assert 4*tv**2 <= W and tv > W/4
print('limits: TV', tv, 'W/4', W/4, 'gap', tv-W/4, '4TV^2', 4*tv**2)
# Finite check of (23), averaging over the exact binomial law.
n = 100
rhs = risk = total = 0
for m in range(n+1):
    t = F(m,n)
    weight = comb(n,m)*p**m*(1-p)**(n-m)
    total += weight
    joint = match(t)
    q = [row[0]/sum(row) if sum(row) else h for row in joint]
    assert all(0 <= x <= 1 for x in q) and t*q[0]+(1-t)*q[1] == h
    r = sum(x*y for x,y in zip(P,q))
    assert lo <= r <= hi and abs(r-h) <= abs(t-p)
    risk += weight*abs(p-r)
    rhs += weight*(abs(t-p)+abs(t-h))/4
assert total == 1 and tv > rhs
print('n', n, 'risk', float(risk), '(23):', tv, '>', float(rhs))
# Vary the imbalance up to the original TV and scale the item distance.
eta = sp.Symbol('eta', positive=True)
first, second = h + eta, h - eta
assert first + second == 1 and second.subs(eta, tv) == min(P)
D = sp.log(sp.cancel((first/h)/(second/h)))
assert D.subs(eta, 0) == 0 and D.subs(eta, tv) == sp.log(ratio)
assert sp.simplify(D.diff(eta) - 1/(first*second)) == 0  # increasing
assert ratio < lower_exp(1) and 1 < slope2
family_tv = ((first-h) + (h-second))/2
family_W = D * (first-h)  # only the excess crosses
leading = sp.limit(family_W/eta**2, eta, 0)
assert family_tv == eta and leading == 4
assert sp.limit(family_tv/family_W, eta, 0) == sp.oo
print('TV', family_tv, 'limit of W/eta^2', leading)
print('OK')
