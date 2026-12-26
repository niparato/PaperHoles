from fractions import Fraction
from math import erfc, exp, expm1, isclose, log, pi, sqrt

print('Theorem 2 (p. 7), (21); (14)-(20); (30) pp. 16-17')
M = d = k = cp = 1
sigma = 2
lo, hi = 0, 1
assert k == d and M == 1 and hi - lo >= Fraction(1, cp*M)
for theta in (-1, 1):
    exponent = max(Fraction(x*theta, sigma)**2 for x in (lo, hi))
    assert exp(exponent) < 2
print('moment <= exp(%s)' % exponent)
rate = Fraction(-1, max(k, 2))
assert rate < 0
# A fixed power of log n cannot offset this negative power of n.
limit = exp(-1.5)/(4*sqrt(2*pi))
assert limit > 0
print('rate exponent', rate, 'lower limit at least', limit)

multiplier = 100
print('recovery samples per doubling:', multiplier)
for m in (16, 64, 256, 480):
    n = 2**m
    T = m*log(2)
    n0 = multiplier*M**2*k*m
    N = n-n0
    assert n0 >= k+1 and 2*N >= n and isclose(n0, multiplier/log(2)*M**2*k*T)
    tau = Fraction(1, n**(2//k))
    assert 0 < tau < T and n*n-1 <= N**3  # h(T) polynomial
    L = log(N)
    A2 = 2*(L-log(L))
    A = sqrt(A2)
    assert 1 <= A2 <= 2*L
    # Supremum of the unnormalized kernel at x=-A, c=0, variance=1.
    assert lo >= 0 and isclose(exp(-A2/2), L/N, rel_tol=1e-12, abs_tol=0)
    # Evaluate after cancelling n to keep Gaussian tails in range.
    phi_scaled = float(Fraction(n, N))*L/sqrt(2*pi)
    tail_scaled = n*(erfc(A/sqrt(2))/2)
    excess = exp(-tau)*(phi_scaled-A*tail_scaled)
    interval = exp(-tau-1.5)*phi_scaled/(2*A2)
    lower = limit*exp(-tau)*float(Fraction(n, N))
    assert 1+1/(2*A2) <= 1.5 and excess >= interval >= lower*(1-1e-14)
    # (30) with Theorem 1's unknown common sqrt(C_score polylog N)
    # factored out of the score sum. Integrate in h, using log h.
    a, total = float(tau), 0
    while a < T:
        b = min(2*a, T)
        va, vb = -expm1(-2*a), -expm1(-2*b)
        assert 0 < va <= vb <= 1
        c = exp(-a)
        h = va/c**2
        assert N*sqrt(h) > 1  # positive log in (20); projection is identity
        x = -A-1/A
        # At the nearest possible sample the kernel is already below threshold.
        log_kernel = -(x/c-lo)**2/(2*h)
        assert log_kernel < log(L)-L
        clipped_radius = sqrt(2*L/h)/c
        assert isclose(clipped_radius, sqrt(2*L/va))
        log_ratio = 2*(b-a)+log(vb/va)
        weighted = vb*log_ratio + sigma**2*((vb/va)*exp(-2*a)-exp(-2*b))
        assert 0 < weighted <= 2*T+log(2)+2*sigma**2
        total += sqrt(T*weighted/2)/sqrt(N)
        a = b
    remainder = 3*float(Fraction(1,n))  # sqrt(tau) + delta + exp(-T)
    print(m, 'W1 >=', excess, '>=', lower, 'RHS coefficients', total, remainder)
    assert lower > remainder
assert excess > total + remainder
print('OK')
