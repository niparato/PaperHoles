from fractions import Fraction as F
from itertools import product
from math import comb, isclose, log, prod, sqrt

print('Theorem 3.3, Assumption 2.2, Definition 2.3, Remark 2.4, Appendix A p. 12')


def psi(r):
    return int(r == 0)


# Enumerate a round with unequal positive weights and heterogeneous losses.
k = N = 4
arms = range(k)
p = [F(i, sum(range(1, k+1))) for i in range(1, k+1)]
assert min(p) > 0 and sum(p) == 1
for losses in ([[F((u+a) % k, k-1) for a in arms] for u in range(N)],
               [[F(1)] * k for u in range(N)]):
    assert all(0 <= 1-x <= 1 for row in losses for x in row)
    mean = [sum(col)/N for col in zip(*losses)]
    first, second = [0]*k, [0]*k
    incurred = mass = 0
    for z in product(arms, repeat=N):
        prob = prod(p[a] for a in z)
        mass += prob
        observed = [row[a] for row, a in zip(losses, z)]
        incurred += prob * sum(observed)/N
        for a in arms:
            estimate = sum((x for x, b in zip(observed, z) if b == a), F(0))/(N*p[a])
            first[a] += prob * estimate
            second[a] += prob * estimate**2
    assert mass == 1 and first == mean and incurred == sum(x*y for x,y in zip(p, mean))
    for a in arms:
        assert second[a] == mean[a]**2 + (1-p[a])*sum(row[a]**2 for row in losses)/(N*N*p[a])
    moment = sum(x*y for x,y in zip(p, second))
    assert moment <= 1 + F(k-1, N)
    print('weighted second moment', moment)

for s in (2, 16, 32):
    grid = list(product(range(s), repeat=2))
    N = len(grid)
    k = s*s
    T = k*k
    assert N == k and max(map(max, grid)) < s == sqrt(N)
    for x,y in grid:
        distances = [max(abs(x-i), abs(y-j)) for i,j in grid]
        assert distances.count(0) == 1 and min(d for d in distances if d) >= 1
    # Open balls change only just after a grid distance. At positive radii
    # the own arm agrees; at zero the full reward range is allowed.
    radii = [F(i,2) for i in range(2*s+1)]
    assert psi(0) == 1 and all(psi(r) == 0 for r in radii[1:])
    for r in radii:
        for a,b in product((0,1), repeat=2):
            if r == 0 or a == b:
                assert abs(a-b) <= psi(r)
    assert sum(d < 1 for d in distances) == 1
    C = 1 + F(k-1,N)
    eta = sqrt(2*log(k)/(T*C))
    upper = log(k)/eta + eta*T*C/2
    scale = sqrt(k*T)
    ratio = upper/scale
    assert eta > 0 and isclose(ratio**2, 2*(2-1/k)*log(k)/k)
    # log(k) < log_2(k) for these powers of two.
    m = k.bit_length()-1
    assert 2**m == k and log(k) < m
    assert ratio**2 < 2*C*m/k
    if s >= 16:
        assert 2*C*m/k < 1
    print(f'{s=} {N=} {k=} {T=} C={C} {eta=} {upper=} {scale=} ratio={ratio:.3f}')
    # Fair independent table: Hoeffding's exponential maximum bound.
    # Each selected arm is fair conditional on history, even for mixed assignments.
    baseline = T * sum(F(x,2) for x in (0,1))
    assert baseline == F(T,2)
    print('expected reward', baseline)
    lam = sqrt(8*log(k)/T)
    gap = log(k)/lam + lam*T/8
    assert isclose(gap, sqrt(T*log(k)/2)) and gap < scale
    print('fair table gap bound', gap, 'vs', scale)
    if s == 2:
        # Exact expectation by summing tails of the maximum of k binomials.
        cdf = best = F(0)
        for j in range(T):
            cdf += F(comb(T,j), 2**T)
            best += 1-cdf**k
        assert 0 < best-baseline <= gap
        print('exact fair table gap', best-baseline)
print('OK')
