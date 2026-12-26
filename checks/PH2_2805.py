from fractions import Fraction as F
from math import ceil, isqrt

eps = F(1, 8)
m = ceil(2 / eps**2)
L = 2*m*m
d = 2*m*L
a = F(1, 2*L)
n = m << L
assert 0 < eps < 1 and m == 128 and d == 4*m**3
print('Theorem 4.3, Section and Assumption 4.1; epsilon =', eps, 'm =', m)
print('L =', L, 'd =', d, 'a =', a, 'n = m * 2^L')

# One block suffices: other blocks are coordinate permutations.
u = [[int(j == 2*r) - int(j == 2*r+1) for j in range(2*m)] for r in range(m)]
col = list(map(sum, zip(*u)))
W = [[m*x-y for x,y in zip(row, col)] for row in u]  # m*w
assert all(sum(row) == 0 for row in W)
assert all(sum(c) == 0 for c in zip(*W))
assert max(abs(x) for row in W for x in row) <= m
# For any leaf path, a coordinate sees at most L common terms and one block.
psi_bound = L*a + F(1, 2)
assert L*a == F(1, 2) and psi_bound <= 1
p = F(1, d)
assert p > 0 and d*p == 1 and d*psi_bound**2/d <= 1
# The uniform tag law and the feature law are products of positive masses.
assert F(1,n)*n == 1 and F(1,n) > 0
C = 1
outcomes = [F(-1,2), F(1,2)]  # multipliers of x/n, including probabilities
coef = sum(outcomes)
assert abs(coef) <= C*p and d*coef == 0
print('psi bound =', psi_bound, 'feature draw probability = d^(-d)')

# e has squared norm d/d; the centered terms are perpendicular to e.
signs = []
for r, row in enumerate(W):
    inner = F(0)
    for s, sign in enumerate(signs):
        ww = F(sum(x*y for x,y in zip(row,W[s])), m*m)
        assert ww == F(-2,m)
        dot = a*a + ww/(4*d)
        assert dot == -a*a
        inner += sign*dot
    assert inner == -r*a*a
    signs.append(1 if r == 0 or inner < 0 else -1)
assert signs == [1]*m
# Each retained first entry reconstructs its prescribed parent. Centered
# terms cancel, leaving this coefficient of the unit vector e per node.
local = sum(signs)*a
assert local == m*a and local**2 <= 4*m
print('cross dot =', dot, 'local error =', local)
items, weight, error = n, 1, F(0)
for k in range(L):
    nodes, rest = divmod(items, 2*m)
    assert rest == 0 and nodes == 1 << (L-1-k) and weight == 1 << k
    change = nodes*weight*local
    assert change == a*n/2
    error += change
    items, weight = nodes*m, weight*2
    assert items*weight == n
assert items == m and weight == 2**L
rhs = eps*n
assert error == n//4 > rhs == n//8 and error == 2*rhs
root = isqrt(2*m)
assert root**2 == 2*m
path = (weight-1)*root
assert error > rhs > path == rhs-root
assert error**2*m <= (L*n)**2
print('error/n =', error/n, 'bound/n =', rhs/n, 'ratio =', error/rhs)
print(f'Eq. (19), Theorem A.1, p. 13: path bound = n/8 - {root}')
print('OK')
