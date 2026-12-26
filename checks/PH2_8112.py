from fractions import Fraction as F
from math import log, prod, isqrt

print('Theorem 3.2, p. 5, (10)-(11); Appendix B, p. 20, (19)')
p = (F(1, 2), F(1, 8), F(3, 8))
y = (1, -1, -1)
A = (F(3, 4), F(1, 8), F(1, 8))
B = (F(3, 4), F(3, 4), F(1, 12))
delta = F(1, 4)
assert min(p) > 0 and sum(p) == 1 and set(y) == {-1, 1}
pi = sum(w for w, t in zip(p, y) if t == 1)
assert pi == F(1, 2) and 0 < delta < 1
assert tuple(w / pi if t == 1 else 0 for w, t in zip(p, y)) == (1, 0, 0)
assert A[0] == B[0] and len({A, B}) == 2
print('p, A, B:', *(' '.join(map(str, v)) for v in (p, A, B)))
print('pi, delta, confidence:', pi, delta, 1-delta)

# C(u) = -log(product(u))/2. The product also distinguishes the CE functions.
def product(u):
    return u * (1-u)

assert len({tuple(map(product, g)) for g in (A, B)}) == 2
lo, hi = min(A+B), max(A+B)
L = 12
assert 0 < lo <= hi < 1 and min(lo, 1-hi) >= F(1, L)
assert log(L) < L  # bounds both log losses; reciprocal bound controls derivatives
print('range, L:', lo, hi, L)

def mean(g):
    return sum(w*u for w, u in zip(p, g))

for g in (A, B):
    variance = sum(w*(u-mean(g))**2 for w, u in zip(p, g))
    assert variance <= F(1, 4)
ma, mb = map(mean, (A, B))
ratio = product(mb)/product(ma)
assert (ma, mb) == (F(7, 16), pi) and ratio == F(64, 63) > 1
print('means, ratio, SAPU gap:', ma, mb, ratio, -log(ratio)/2)

# exp(-8 R(g)) is rational.
def correct(g):
    return tuple(u if t == 1 else 1-u for u, t in zip(g, y))

counts = tuple(int(8*w) for w in p)
assert all(F(k, 8) == w for k, w in zip(counts, p))

def score(g):
    return prod(u**k for u, k in zip(correct(g), counts))

ratios = tuple(a/b for a, b in zip(correct(A), correct(B)))
assert ratios == (1, F(7, 2), F(21, 22))
assert score(A) > score(B)
print('correct probability ratios:', *ratios)
print('CE gap: %.6f' % (log(score(A)/score(B))/8))
# exp(2 * (limiting SAPU(A) - R(A)))
bias_ratio = correct(A)[0]*correct(A)[1] / (A[0]**2 * product(ma))
assert score(A) == (correct(A)[0]*correct(A)[1])**4
S = L**2
rhs = L * F(1, 2) / isqrt(S)
assert bias_ratio == F(128, 27) and log(bias_ratio)/2 > rhs
print('bias ratio, limiting gap, S, (19) RHS:', bias_ratio, log(bias_ratio)/2, S, rhs)
print('OK')
