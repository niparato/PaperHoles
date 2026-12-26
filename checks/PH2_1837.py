from fractions import Fraction as F
from math import sqrt, log, isclose

# Matrices arise by summing the two outcome features for each trajectory.
def calc(n):
    assert n >= 2 and n % 2 == 0
    K = n**4
    N = K // 2
    u, v = (F(1), F(0)), (F(1), F(1))
    a, b = F(N + 2), F(N)
    L = ((a+b, b), (b, a+b))
    det = L[0][0]*L[1][1]-L[0][1]*L[1][0]
    def inv(x):
        return ((L[1][1]*x[0]-b*x[1])/det,
                (-b*x[0]+L[0][0]*x[1])/det)
    def norm2(x):
        return sum(x[i]*L[i][j]*x[j] for i in range(2) for j in range(2))
    iu = inv(u)
    hat = tuple(u[i]-2*iu[i] for i in range(2))
    p = F(1, n*n+1)
    witness = (1-p, p)
    d0 = norm2(tuple(u[i]-hat[i] for i in range(2)))
    d1 = norm2(tuple(witness[i]-hat[i] for i in range(2)))
    assert 0 <= p <= 1 and sum(witness) == 1
    assert d0 < F(7,5) and d1 < F(7,5) and F(7,5) < F(25,8)
    # The omitted terms of beta are positive.
    beta = 5*sqrt(2)/4 + (2/sqrt(2))*(2*log(4)+2*log(4+2*K))
    assert beta**2 >= F(25,8) and d0 < beta**2 and d1 < beta**2
    # Observed features u and v produce this positive definite covariance.
    cov = ((2*N,N),(N,N))
    assert cov[0][0]*cov[1][1]-cov[0][1]**2 == N*N > 0
    # Its inverse (1,1) entry gives both all-direction suprema.
    ratio = F(cov[1][1], N*N)
    assert ratio == F(2,K) and ratio <= F(4,K) and ratio <= F(16,K)
    q = F(n+1,n*n+1)
    assert (q-p)**2 == p*(1-p) and q < 1 and q > F(1,n)
    assert 1-q < 1-F(1,n)
    delta = tuple(witness[i]-u[i] for i in range(2))
    D = sqrt(float(norm2(delta)))
    z = sqrt(float(iu[0]))
    lhs, rhs = sqrt(D*z), beta*z
    return K, d0, d1, beta, lhs, rhs

for n in (2, 4, 16, 256, 65536):
    K, d0, d1, beta, lhs, rhs = calc(n)
    print('n', n, 'K', K, 'distances', d0, d1, 'beta', beta)
    if n == 65536:
        assert lhs > rhs
        assert f'{lhs:.7f}' == '0.0000164'
        assert f'{rhs:.10f}' == '0.0000000358'
        print('C.15 sides about', f'{lhs:.7f}', f'{rhs:.10f}')
# For n=(256m)^2, log(n)<=sqrt(n), so for c<=m the RHS
# is at most 3/(524288 m^2), strictly below 1/(65536 m^2).
assert F(96,256**3) == F(3,524288)
assert F(3,524288) < F(1,65536)
print('Theorem 5.12 page 9; assumptions 5.1 5.11; C.15 page 29')
print('25/8 7/5 24 65536 524288')
print('OK')
