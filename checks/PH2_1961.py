from fractions import Fraction as F
from itertools import product
from math import comb, sqrt

n = k = 2
W = ((0, 1), (1, 0))
s = (1, 10)
P = ((F(1, 2), F(1, 2)), (F(1, 2), F(1, 2)))
bins = ((0,), (1,))
beta = tuple(s[b[0]] for b in bins)
assert n == len(W) == len(s) == len(P) and k == len(P[0])
assert all(W[i][j] == W[j][i] and W[i][j] >= 0 for i in range(n) for j in range(n))
assert all(W[i][i] == 0 and s[i] > 0 and sum(P[i]) == 1 and all(0 <= p <= 1 for p in P[i]) for i in range(n))
degrees = tuple(map(sum, W))
assert degrees == (1, 1) and s != degrees
assert sorted(i for b in bins for i in b) == list(range(n))
assert all(beta[j] <= s[i] for j, b in enumerate(bins) for i in b)
m = sum(map(len, bins))
means = [[sum(P[i][l] for i in b) / len(b) for b in bins] for l in range(k)]
def H(q, b, p, m):
    return sum((F(comb(m, r)) * p**r * (1-p)**(m-r) / (q+r*b) for r in range(m+1)), F())
M = [[sum(W[i][j]*P[i][l]*(1-P[j][l]) for j in range(n)) for l in range(k)] for i in range(n)]
h = [H(s[0], beta[0], means[0][0], m) * H(s[0], beta[1], means[0][1], m), H(s[1], beta[0], means[0][0], m) * H(s[1], beta[1], means[0][1], m)]
U = sum(float(M[i][l])*sqrt(float(h[i])) for i in range(n) for l in range(k))
expectations = []
for l in range(k):
    total = F()
    for a in product((0, 1), repeat=n):
        prob = F(1)
        for i in range(n):
            prob *= P[i][l] if a[i] else 1-P[i][l]
        volume = sum(s[i]*a[i] for i in range(n))
        cut = sum(W[i][j]*a[i]*(1-a[j]) for i in range(n) for j in range(n))
        total += prob * (F(cut, volume) if volume else 0)
    expectations.append(total)
graphcut = sum(expectations)/2
assert h == [F(71,396), F(1687,316800)]
assert expectations == [F(11,40)]*2
assert U < 0.249 < float(graphcut)
# The conditioned edge has no remaining random coordinates; its reciprocal
# expectation is 1/s_i, while the common envelope is sqrt(h[i]).
for i in range(n):
    assert h[i] < F(1, s[i]**2)
print('Equation (27), page 5; Equation (3), Equation (5), Theorem 2')
print('sizes 1, 10; H products 71/396 and 1687/316800')
print('each expected VolCut', expectations[0], 'sum', sum(expectations), 'GraphCut', graphcut, '= 0.275')
print('U =', format(U, '.10f'), '; gap =', format(float(graphcut)-U, '.10f'))
print('conditioned reciprocals 1 and 1/10; envelope values', *(format(sqrt(float(x)), '.10f') for x in h))
print('OK')
