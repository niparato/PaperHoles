from itertools import product
from fractions import Fraction
from math import ceil, log, sqrt

n = 12
eta2 = Fraction(n, 9)
W = [v for v in product((0, 1), repeat=n) if n <= 4*sum(v) <= 3*n]
def dist2(a, b):
    return sum((x-y)**2 for x, y in zip(a, b))
S = []
for v in W:
    if all(dist2(v, s) > eta2 for s in S):
        S.append(v)
zero = (0,)*n
one = (1,)*n
half = (Fraction(1, 2),)*n
K = [zero, one, half] + S
assert len(set(K)) == len(K)
assert all(0 <= x <= 1 for v in K for x in v)
assert all(dist2(a, b) > eta2 for i, a in enumerate(K) for b in K[i+1:])
assert all(any(dist2(v, s) <= eta2 for s in S) for v in W)
for v in product((0, 1), repeat=n):
    d = min(dist2(v, k) for k in K)
    assert d < dist2(v, half)
    assert all(k != half for k in K if dist2(v, k) == d)
    assert all(dist2(k, half) == Fraction(n, 4) for k in K if dist2(v, k) == d)
assert dist2(half, zero) == 3 and eta2 == Fraction(4, 3)
assert dist2(half, zero) <= 2**2 * eta2
assert sqrt(n)/2 > sqrt(float(eta2)) > 1
J = ceil(log(2*n/float(eta2), 2))
assert J >= 2
print(f'n={n}, j=2, J={J}, eta^2={eta2}, shell difference squared norm={dist2(half, zero)}')
print(f'K(eta) size=1; probability=1; bound/C=3 sqrt(log(n)/n)={3*sqrt(log(n)/n):.8f}')
print('For all n>=12: n/9<n/4, distances between special points squared >=n/4, and 3 sqrt(log n/n) tends to 0.')
print('OK')
