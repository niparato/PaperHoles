from fractions import Fraction as Q
from itertools import product
from math import log


d, k = 2, 1
x, w = (1, 1), (1, 0)
points = list(product((1, -1), repeat=d))
f = dict(zip(points, (1, Q(1, 10), 1, -1), strict=True))
masses = (1, 100, 1, 1000)
D = {z: Q(n, sum(masses)) for z, n in zip(points, masses, strict=True)}
print(points, list(map(str, f.values())), masses, sum(masses))
assert x in points and all(abs(y) <= 1 for y in f.values())
assert all(p > 0 for p in D.values()) and sum(D.values()) == 1
assert len(w) == d and max(map(abs, w)) <= 1
assert k >= 1 and sum(v != 0 for v in w) <= k


def score(z):
    return sum(a*b for a, b in zip(w, z, strict=True))


assert score(x) == f[x]
A = [z for z in points if score(z) == score(x)]
p = sum(D[z] for z in A)
assert A == points[:2] and p > 0
P = sum(D[z]*abs(f[z]-f[x]) for z in A)/p
loss = {z: abs(score(z)-f[z]) for z in points}
L = sum(D[z]*loss[z] for z in points)
F = sum(D[z]*loss[z]**2 for z in points)
print('A:', A, p, 'absolute losses:', list(map(str, loss.values())))
print('P:', P, 'unconditional absolute loss:', L, 'F:', F)
assert P == sum(D[z]*loss[z] for z in A)/p > L
assert P**2 > F and P**2 <= F/p
print('sqrt(F):', format(float(F)**0.5, '.6f'))

eps = delta = Q(1, 10)
m = 4000000
assert 0 < eps <= 1 and 0 < delta <= 1 and isinstance(m, int)
threshold = (32*log(2*d) + 8*log(2/delta))*(k+1)**2/eps**4
assert m >= threshold
print('eps, delta, m:', eps, delta, m, 'threshold (32, 8): about', round(threshold))
# Each of the m iid squared losses has mean F, hence so does their mean.
mean = m*F/m
r = Q(1, 2)
assert P > r + eps
success_bound = mean/r**2
assert success_bound < 1-delta
print('success requires empirical loss above', r**2, 'since', P, '>', r+eps)
print('Markov:', success_bound, '<', 1-delta)
print('limiting RHS:', format(float(F)**0.5 + float(eps), '.6f'))
assert P > eps and (P-eps)**2 > F
print('OK')
