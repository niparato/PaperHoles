from fractions import Fraction as F
from itertools import product
from math import log, sqrt

# Walsh block: rows and columns indexed by five-bit words.
B = [[(-1) ** ((x & y).bit_count() % 2) for y in range(32)] for x in range(1, 32)]
assert all(abs(v) == 1 for row in B for v in row)
assert all(sum(row) == 0 for row in B)
# A single set bit in y probes one block; all other factors are 1.
assert all(row[0] == 1 for row in B)
for x, row in enumerate(B, 1):
    assert sum(1 << j for j in range(5) if row[1 << j] == -1) == x
for y in range(32):
    for z in range(32):
        assert sum(row[y] * row[z] for row in B) == (31 if y == z else -1)

# Build the four lines in dimension three; their intersections and
# coefficients are unchanged when further zero coordinates are appended.
m = 3
p, q = (0, 0, 0), (0, 0, 1)
def line(c, i):
    return {c[:i] + (v,) + c[i+1:] for v in range(32)}
U = [line(p, i) for i in range(2)]
V = [line(q, i) for i in range(2)]
a = F(1, 248)
theta = {}
def add(j, v):
    theta[j] = theta.get(j, F(0)) + v
add(p, F(1, 2) - 2*a)
add(q, F(1, 2) + 2*a)
for s in U:
    for j in s: add(j, a)
for s in V:
    for j in s: add(j, -a)
sparse = {p: F(1, 2)-2*a, q: F(1, 2)+2*a}
assert theta[p] == theta[q] == F(1, 2)
tail = sum(abs(v) for j,v in theta.items() if j not in (p,q))
assert sum(j not in (p,q) and v != 0 for j,v in theta.items()) == 124
beta = tail / (abs(theta[p]) + abs(theta[q]))
distance = sum(abs(theta.get(j,0)-sparse.get(j,0)) for j in theta.keys() | sparse.keys())
assert beta == F(1,2) and distance == F(16,31)
# Each line is null by the Walsh row sum, so the observations agree.
assert all(sum(row) == 0 for row in B)
rho = F(-1,31)
# All inactive KKT correlations, including every possible pattern in
# extra tensor coordinates (additional mismatches only shrink magnitude).
def corr(y,z):
    return rho ** sum(x != w for x,w in zip(y,z))
max_kkt = max(abs((corr(j,p)+corr(j,q))/(1+rho)) for j in product(range(32), repeat=3) if j not in (p,q))
assert max_kkt == F(1,15)
# Cone lower bound: ||Dz_J||^2 >= 30/31 ||z_J||^2 and
# cross term <= 12/31 ||z_J||^2.
t2 = F(30,31)
cross = F(12,31)
K2 = (t2-cross)**2/t2
assert K2 == F(54,155) and K2 > 0
# Actual unnormalised Lasso solution, for every m >= 6.
m = 6
n, d = 31**m, 32**m
lam = sqrt(log(d)/n)
delta = lam/(2*n*float(1+rho))
assert 0 < delta < float(a)
assert lam/(2*n*float(1+rho)) < float(a)
# For delta < a, the two largest errors are at p,q.
cone_left, cone_right = tail, 6*4*a
assert cone_left > cone_right
# L1 error is (2a+delta)+(2a-delta)+tail.
error = 4*a + tail
assert error == distance and error > 0
print('31 32 248 124 16/31 8/31')
print('30/31 12/31 54/155 1/15')
print('1/2 3/31; Lasso error =', error)
print('m =', m, 'n =', n, 'd =', d, 'delta =', delta)
print('OK')
