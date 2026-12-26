from fractions import Fraction as F
from math import isqrt, pi, sqrt

print('Theorem 7.1 p. 19; 5.1 p. 12; 6.1 p. 16; locality p. 4; Claim 7.7 p. 20; soundness p. 21')
k, d, eps = 2, 1, F(1, 10)
b, a = F(1, 8), F(1, 2)
assert 0 < eps < F(2, 3) and k*d < 3
assert k*b*b < (1-a)**2
print('epsilon', float(eps), 'growth', sqrt(k)*float(b)+float(a))


def tent(j, u):
    return max(F(0), 1-abs(2*N*u-2*j-1))


for N in (4, 6, 12, 32):
    m = 4*N*N
    n = 5+m
    assert N >= 4 and N % 2 == 0 and isqrt(m)**2 == m
    # All tents are affine between successive grid points.
    grid = [F(i, 2*N) for i in range(2*N+1)]
    rows = [[tent(j, u) for u in grid] for j in range(N)]
    overlaps = [sum(row[i] or row[i+1] for row in rows) for i in range(2*N)]
    assert max(overlaps) == 1
    for row in rows:
        assert row[0] == row[-1] == row[N] == 0 and max(row) == 1
        area = sum((l+r)/(4*N) for l, r in zip(row, row[1:]))
        width = sum(bool(l or r) for l, r in zip(row, row[1:])) * F(1, 2*N)
        assert width == F(1, N) and 1-width > F(1, 2)
        assert area == F(1, 2*N)
        # At a phase basis vector the amplitude vanishes; at a tail vector u=1/2.
        basis = [b*(i <= 2) + a*(i > 5)*row[N] for i in range(1, n+1)]
        assert sum(map(bool, basis)) == k and min(filter(bool, basis)) == b
    # Compare eta=2^(-2^(2n)) by exponents, including the stricter nested reading.
    exponent = 1 << (2*n)
    assert exponent > (1 << n) and exponent > (2*n)**2
    assert F(1, 2**(2*n)) < min(eps/(16*k*k), b/(n*k)**2, F(1, 1000*k*k))
    # Cauchy-Schwarz and E|Z| = sqrt(2/pi); pi < 4 suffices.
    factor = area*a*m/isqrt(m)
    assert factor == F(1, 2) and factor**2*F(2, 4) > eps**2
    # In units of sqrt(n), compare the singleton change and twice the diagonal value.
    change = 4*b
    t = F(5, 4)
    twice_value = 2*k*b*t
    assert k*t*t < 4 and change < twice_value and n*twice_value**2 > 4
    for null_reject in (F(1, 3), eps/4, F(0)):
        required = (F(2, 3)-null_reject)*N/max(overlaps)
        assert required >= F(N, 3)
        q = (N-1)//3
        assert null_reject + q*max(overlaps)/N < F(2, 3)
    print('N', N, 'n', n, 'area', area, 'distance >=', float(factor)*sqrt(2/pi),
          'kappa <=', change, '*sqrt(n); twice value =', twice_value, '*sqrt(n); q >=', F(N, 3))
print('OK')
