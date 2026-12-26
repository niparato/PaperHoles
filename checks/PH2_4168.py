from fractions import Fraction as F
from itertools import product
from math import ceil, gcd, prod, pi, sin

print('Proposition 4.6 p. 7; Definition 2.3; Section 4.1; Appendix H p. 22; Lemmas D.5-D.6 p. 20')
d = 1
alpha = F(1, 2)
radius = F(1, 16)
boxes = 2 * radius.denominator
assert 0 < alpha < 1 and 0 < radius < F(1, 2)
assert F(2, boxes) <= radius
print('a = sin^2(pi/16) =', sin(pi * float(radius))**2, 'subdivisions', boxes)

# On [0,1/2], sin^2(pi*u) is strictly increasing. Compare phases exactly.
def phase(j, x):
    u = (j*x) % 1
    return min(u, 1-u)


def phases(j, xs):
    lam_sq = (j-1)**2 - 1
    assert j >= 2 and lam_sq >= 0 and 1 + lam_sq == (j-1)**2
    return [phase(j, x) for x in xs]


def mass(j, u):
    # Each period contributes two intervals of length u/j in x.
    assert 0 <= u <= F(1, 2)
    return j * 2 * u / j


primes = (17, 19, 23)
xs = [F(1, p) for p in primes]
assert all(0 <= x < 1 for x in xs) and len(set(xs)) == len(xs)
n = len(xs)
seen = {}
for m in range(boxes**n + 1):
    cell = tuple(int(boxes*((m*x) % 1)) for x in xs)
    if cell in seen:
        h = m - seen[cell]
        break
    seen[cell] = m
else:
    raise AssertionError('no collision')
assert 1 <= h <= boxes**n and max(phase(h, x) for x in xs) < F(1, boxes)
assert max(phases(2*h, xs)) < radius
j = next(i for i in range(2, 2*h+1) if max(phases(i, xs)) <= radius)
scores = sorted(phases(j, xs))
assert len(set(scores)) == n and max(scores) <= radius  # zero positive-part loss
print('sample', xs, 'h', h, 'first zero-loss frequency', j)
reuse_bound = mass(j, radius)
assert reuse_bound == F(1, 8)
for n in range(1, 102, 2):
    k = ceil((1-alpha)*(1+F(1, n))*n)
    assert 1 <= k <= n and k == (n+1)//2
    hold = F(sum(rank <= k for rank in range(1, n+2)), n+1)
    assert hold == 1-alpha > reuse_bound
    bias = abs(1-alpha-reuse_bound) - abs(1-alpha-hold)
    assert bias == F(3, 8)
    if n == len(xs):
        coverage = mass(j, scores[k-1])
        assert coverage <= reuse_bound
        print('conditional reuse coverage', coverage)
print('reuse <=', reuse_bound, 'hold-out', hold, 'bias >=', bias)
# Squaring the claimed inequality would require n <= factor*C^2.
factor = (d+1)/bias**2
assert factor > 0
for C in (1, 10, 100):
    n = 2*int(factor*C*C/2)+1
    assert n % 2 and bias**2 > F(C*C*(d+1), n)
print('required n <=', factor, '* C^2')

modulus = prod(primes)
patterns = set()
for bits in product((0, 1), repeat=len(xs)):
    j = 0
    for p, bit in zip(primes, bits):
        q = modulus//p
        assert gcd(p, q) == 1
        j += (0 if bit else (p-1)//2)*q*pow(q, -1, p)
    j = j % modulus + modulus
    us = phases(j, xs)
    assert all(u == (0 if b else F(p-1, 2*p)) for u, b, p in zip(us, bits, primes))
    pattern = tuple(int(u <= radius) for u in us)
    assert pattern == bits
    patterns.add(pattern)
    print(j, pattern)
assert len(patterns) == 2**len(xs) and len(xs) > d+1
print('VC >=', len(xs), '> claimed', d+1)

# Repair: epsilon = ceil((1+n)(1-alpha))/n - (1-alpha) of Theorem 4.1 lies in [0, 2/n),
# and 2/n <= 2*sqrt(V/n) for V >= 1, so C*sqrt(V/n) + 2/n <= (C+2)*sqrt(V/n).
for n in range(1, 121):
    assert F(2, n)**2 <= F(4, n)
    for i in range(1, 60):
        level = F(i, 60)
        eps = F(ceil((1+n)*(1-level)), n) - (1-level)
        assert 0 <= eps < F(2, n)
print('Theorem 4.1 p. 5: 0 <= epsilon < 2/n, so gap <= C sqrt(V/n) + 2/n for VC dimension V')
print('finite V for formulas with exponentials: Karpinski and Macintyre 1997')
print('OK')
