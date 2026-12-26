from fractions import Fraction as F
from math import ceil, isqrt, log2


# The uniform law assigns each subinterval its length.
def mass(lo, hi):
    assert 0 <= lo <= hi <= 1
    return hi - lo


def block_size(m, T):
    return min(2**m, ceil(2**((m + 1) / 2) * log2(T)))


def check(n):
    T = n*n
    beta = k1 = k2 = 1
    assert log2(T) >= 1/k1
    for j in range(n+1):
        x = F(j, n)
        assert k1*x**beta <= mass(1-x, 1) <= k2*x**beta
        mu = 1-x
        # Reward equals current mean; only a played arm can change.
        kept, other, unseen = mu, 0, mu
        assert all(0 <= y <= 1 for y in (mu, kept, other, unseen))
        assert kept == unseen == mu and other <= mu

    first = range(block_size(1, T))
    assert len(first) == 2
    u = F(1, n)
    event = mass(0, u)/len(first)
    assert event == F(1, 2*n)
    # At the largest allowed gap, check (5) squared for every length.
    safe = {first[0]}
    for h in range(1, T+1):
        assert first[0] in first[:isqrt(h)]
        if (h*u)**2 > F(h, k1*k1):
            safe.clear()
    assert safe
    # Both a restart and an ordinary block change use fresh labels.
    for m in range(1, ceil(log2(T))+1):
        size = block_size(m, T)
        later = range(len(first), len(first)+size)
        assert later and safe.isdisjoint(later)
        # Repair: 2|A_m| log T exceeds the right side of (5) for every h <= 2^m.
        assert (2*size*log2(T)*k1)**2 > 2**m

    N = T - 2**1
    fresh_gap = F(1, 2) * mass(0, 1)  # integral of u du
    repeat_gap = 1-other
    mean_lower = N*min(fresh_gap, repeat_gap)
    upper = N*max(1, repeat_gap)
    threshold = F(N, 4)
    p = (mean_lower-threshold)/(upper-threshold)
    assert 0 < threshold < mean_lower == F(N, 2) < upper == N
    assert p == F(1, 3)
    failure = event*p
    assert failure == F(1, 6*n) > F(1, T)
    stationary_scale = isqrt(T)  # zero shifts, beta = 1
    assert stationary_scale**2 == T and threshold > stationary_scale
    print(f'{n=} {T=} P(E)={event} safe witness={safe} S threshold={threshold}',
          f'conditional bound={p} joint bound={failure} budget={F(1,T)}',
          f'ratio to sqrt(T)={threshold/stationary_scale}')


print('Section 2.1; Appendix B.2, p. 22, (21)-(23)')
for n in (7, 8, 16, 64, 256):
    check(n)
print('OK')
