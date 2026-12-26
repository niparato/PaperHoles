from fractions import Fraction as F
from math import ceil, exp, isqrt, log, pi, sqrt

print('Theorem 11 (p. 19); equations (7)-(9), (C.6) p. 44, proof p. 48')
p = delta = w = F(1, 2)
assert 0 < p < 1 and 0 < delta < 1 and 0 < w < 1
# X is constant; each domain has uniform Y on [a,b].
target = source = (0, -1, 1)
h = h0 = 1
means = []
for x, a, b in (target, source):
    mu = F(a+b, 2)
    means.append(mu)
    var = F((b-a)**2, 12)
    assert abs(x) <= 1 and mu == 0 and var == F(1, 3)
    density = F(2, b-a)  # two preimages of each interior absolute residual
    q = p/density
    assert density == 1 and 0 < q < b == -a and q == F(1, 2)
assert source == target and 0 < h and abs(means[1]-means[0]) <= h0
print('noise variance', var, 'density', density, 'q2', q, 'width center', 2*q)

for m in (4096, 16384):
    N = T = m*m
    L = (T-1)*m
    eta = rho = F(1, N**2)
    for truth in means:
        assert int(abs(0-truth) >= eta) <= rho and 0 < rho < 1
    rate = eta + rho
    assert rate == F(2, m**4)
    weight = w/(N*w+1)
    assert N*weight + 1/(N*w+1) == 1
    rank = ceil(p/weight)
    assert (rank-1)*weight < p <= rank*weight and rank == N//2+1 <= N
    step = F(1, 4*m*m)
    assert F(1, 4)/step == m*m
    index = T//20+1
    assert 1 <= index <= T
    print('m, N, L, source rank, grid step, 0.05 order index:', m,N,L,rank,step,index)

    # DKW on both original samples, then conditionally on each complement.
    eps = F(1, 16)
    r = sqrt(3*log(m)/L)
    bad = sum(2*exp(-2*n*eps**2) for n in (m,N)) + 2*T*m**-6
    # On this event the original order statistics are within eps of rank/n.
    left, right = F(rank,N)-F(1,4), F(rank,N)+F(1,4)
    assert left+eps < p-eps and p+F(1,m)+eps+step < right-eps
    assert left-2*eps-r > 0 and right+2*eps+r+1/L < 1
    ell = log(log(L))
    c = (-log(-log(1-delta))+2*ell+log(ell/pi)/2)/sqrt(2*ell)
    # (7): empirical CDF = count/(L+1), gamma = count+1.
    err = r+1/L+abs(c)/(2*sqrt(L))
    assert err < 1/(2*m)
    for k in (m//2-1, m//2+1):
        g = F(k,m)
        count = int(L*(g+r if g<p else g-r))
        gamma = ceil((L+1)*F(count,L+1))+1
        u = F(gamma,L)
        corrected = min(1, u+c*sqrt(u*(1-u)/L))
        assert abs(corrected-g) <= err
        assert g+err < p if g<p else g-err > p
    print('c, uniform error bound, half jump:', c,err,1/(2*m))

    # Exact binomial tail for P(U_(m/2) > (1+z/sqrt(m))/2), z=1/2.
    root = isqrt(m)
    assert root**2 == m
    z = F(1,2)
    s = (1+z/root)/2
    a, b = s.numerator, s.denominator-s.numerator
    term = b**m
    total = term
    for k in range(1,m//2):
        term, rem = divmod(term*(m-k+1)*a, k*b)
        assert not rem
        total += term
    prob = F(total,(a+b)**m)
    assert float(prob)-bad > 0.3
    gap = 2*(s-q)
    appendix = float(rate)+1/sqrt(L)
    assert gap/2 > appendix and gap > 1/sqrt(N) > rate
    # CLT variance of twice the uniform median, and vanishing grid rounding.
    assert 4*p*(1-p)/density**2 == 1 and 2*root*step < z
    print('lower bound on P(width error >', gap, '):',float(prob)-bad)
    print('theorem rate, C.6 half-width rate, pooled rate:',rate,appendix,1/sqrt(N))
print('OK')
