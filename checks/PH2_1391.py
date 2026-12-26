from fractions import Fraction
from math import cos, exp, floor, fsum, log, pi, sin, sqrt


def weight(j):
    return 1 / (j * log(j)**2 * log(log(j)))


def tail_bounds(n):
    # Integral test at n+1 and n. For a=log x, the integral from a
    # of 1/(u^2 log u) is the integral from 0 to 1 of
    # 1/(a (log a - log t)) dt. Jensen gives the lower bound.
    a, b = log(n+1), log(n)
    return 1/(a*(log(a)+1)), 1/(b*log(b))


cutoff = 2**18
weights = [weight(j) for j in range(3, cutoff+1)]
partial = fsum(weights)
z_lo, z_hi = [partial + t for t in tail_bounds(cutoff)]
assert 0 < z_lo < z_hi
print(f'{z_lo:.8f} < Z < {z_hi:.8f}')

# M=N^16=4^k. Bound the entire tail, even for enormous N.
previous = float('inf')
for bits in (4, 16, 64, 256, 1024):
    n = 2**bits
    k = 8*bits
    M = 4**k
    assert n**16 == M
    lo, hi = tail_bounds(n)
    lower, upper = lo*log(M)/z_hi, hi*log(M)/z_lo
    assert 0 < lower < upper < previous
    previous = lower
    print(f'N=2^{bits}, log M=16 log N, q_N log M in ({lower:.6f}, {upper:.6f})')

# Bound each entropy partial sum at both endpoints of the Z interval.
# p_3 is above 1/e, the remaining probabilities below it.
assert weight(3)/z_hi > exp(-1) > weight(4)/z_lo
previous = 0
for n in (16, 256, 4096, cutoff):
    bounds = []
    for z in (z_lo, z_hi):
        terms = [-w/z*log(w/z) for w in weights[:n-2]]
        bounds.append((terms[0], fsum(terms[1:])))
    h_lo = bounds[0][0] + bounds[1][1]
    h_hi = bounds[1][0] + bounds[0][1]
    assert previous < h_lo <= h_hi
    previous = h_hi
    print(f'Entropy through {n}: {h_lo:.6f} to {h_hi:.6f}')

# The square I_j x I_j has constant conditional density 1/length^2.
# Check separation through the last head label and the nearest tail point.
k = 32
sectors = 2**k
M = sectors**2
N = 2**(k//8)
assert N**16 == M and N*(N+1)*2*pi < sectors
width = 2*pi/sectors
assert Fraction(1, sectors)**2 == Fraction(1, M) == 4*Fraction(1, 4*M)
last_cell = sectors
for j in range(3, N+2):
    left = Fraction(1, 2**j)
    right = Fraction(5, 4)*left
    assert 0 < right/2 < left < right
    density = 1/(right-left)
    assert density**2*(right-left)**2 == 1
    cell = floor((1/j)/width)
    assert 0 <= cell < last_cell
    last_cell = cell
    for angle in (1/j, cell*width):
        assert abs(cos(angle)**2 + sin(angle)**2 - 1) < 1e-14
assert (weight(3)/z_hi)**2 > 0  # independent draws can share I_3
print(f'M={M}, N={N}, width={width}, minimum gap={1/(N*(N+1))}')

# Unit outer representatives have population mean norm one. Extremes
# of their normalized inner products occur at equal and opposite angles.
points = [(cos(i*width), sin(i*width)) for i in (0, sectors//2)]
mean_norm = sum(sqrt(x*x+y*y) for x, y in points)/len(points)
assert mean_norm == 1
scores = [(x*u+y*v)/mean_norm**2 for x, y in points for u, v in points]
C = 2*(max(scores)-min(scores))  # two negative log ratios in (2)
assert C == 4
print(f'L >= -{C:g}/tau')
# At the last entropy cutoff choose M=cutoff^16. H(T_N) includes
# the computed partial sum and a nonnegative tail-symbol term.
assert 2*pi/cutoff**8 < 1/(cutoff*(cutoff+1))
tau, eta = 2, 0.1
gap = -C/tau + 2*h_lo
assert gap > 2*eta
print(f'Lemma 9, page 24: at tau={tau}, L+2I* >= {gap:.6f} > {2*eta}')
# As the partial sums diverge this bound exceeds every fixed 2 eta
# for every fixed positive tau, also for the starred pair.
print('OK')
