from fractions import Fraction as F
from itertools import product
from math import comb, factorial, log

p, s = 3, 2
q = F(1, 2)
masks = list(product((0, 1), repeat=p))
assert len(masks) == 2**p and all(q**sum(m)*(1-q)**(p-sum(m)) == F(1, 8) for m in masks)
assert sum(1 for m in masks if m[0] == 0) == 4
I = (1, 1, 1)
H = (2, 1, 1)
assert all(x > 0 for x in I + H) and H[0]*I[1] != H[1]*I[0]
assert all(sum(m) <= s and all((H[i]-I[i])*m[i] == 0 for i in range(p)) for m in masks if m[0] == 0)
P = p*(p+1)//2
P1 = sum(F(comb(p-1, i))*q**(i+1)*(1-q)**(p-1-i) for i in range(s))
P2 = sum(F(comb(p-2, i))*q**(i+2)*(1-q)**(p-2-i) for i in range(s-1))
ps = factorial(P)*P1**p*P2**(P-p)
assert P == 6 and ps == F(1215, 16384) and 0 < ps < 1
print('p_s =', ps, 'equation (28)')
# Canonical singleton and pair support types form a basis of symmetric dyads:
# singleton pivots are diagonal, and each pair has its own off-diagonal pivot.
canonical = [m for m in masks if 1 <= sum(m) <= s]
assert len(canonical) == P and sum(sum(m) == 1 for m in canonical) == 3
columns = [[F(m[0]**2), F(m[1]**2), F(m[2]**2), F(m[0]*m[1]), F(m[0]*m[2]), F(m[1]*m[2])] for m in canonical]
# Exact Gaussian elimination of the six representative dyads. General positive
# values have the same nonzero diagonal and unique off-diagonal pivots.
rank = 0
for col in range(P):
    pivot = next((r for r in range(rank, P) if columns[r][col]), None)
    if pivot is None:
        continue
    columns[rank], columns[pivot] = columns[pivot], columns[rank]
    for r in range(rank+1, P):
        factor = columns[r][col] / columns[rank][col]
        columns[r] = [a-factor*b for a, b in zip(columns[r], columns[rank])]
    rank += 1
assert rank == P
# A finite illustration of the failure, taking the hidden constant to be one.
delta = F(1, 10**30)
f = p*p*(float(2/ps**2)*log(2/float(delta)))**(1/p**2)
from math import ceil
n = ceil(f)
assert n == 28 and F(1, 2**n) > delta
print('delta = 10^-30; n = 28; failure >= 2^-28 > 10^-30')
b = F(factorial(P), 8**P)
N = 16
lower = comb(N, P)*b
assert lower == F(45045, 2048)
# log(2)<1 and 2*lower^2 > 16 imply 2 exp(-2 lower^2)<2^-16.
assert 2*lower**2 > 17 and log(2) < 1
assert 2*lower**2 > 17*log(2)
assert F(1, 2)**N == F(1, 65536)
print('N = 16; E[X] >=', lower, '; P(X=0) >= 2^-16')
print('2 exp(-2 E[X]^2) <=', 2*__import__('math').exp(-2*float(lower)**2), '< 2^-16 =', float(F(1,2)**N))
print('P = 6; canonical support probability =', b, '; missing support <= 6(7/8)^n')
print('Theorem 4 p. 7; Assumption 1; p. 33; ninth-root exponent 1/9')
print('OK')
