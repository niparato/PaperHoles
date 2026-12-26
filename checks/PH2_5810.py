from fractions import Fraction as F
from math import ceil, comb, e, erfc, exp, isqrt, log, log1p, pi, sqrt

# A finite member of the family. Work with score bounds, not dense arrays.
K, N = 2, 2**512
m, p = N // K, N**2
d, delta = K*p, F(1, N)
tau, eta = F(3, 4), F(4, 3)
c = 10
t = (N**c - 1).bit_length()
L = t + 2
assert K*m == N and (N//2)*2 == N
blocks = [range(k*p, (k+1)*p) for k in range(K)]
assert blocks[0].start == 0 and blocks[0].stop == blocks[1].start
assert blocks[1].stop == d and all(b.stop-b.start == p for b in blocks)
assert delta**2*p == 1 and eta > 0
r = log(N)
s = ceil(sqrt(r))
assert p >= 64*(s+1)**2 and N >= 8*pi*K**2*r**3
assert 0 < delta and (8*delta)**2*p <= r
assert tau > F(1, 2) and 9*F(p, 32) > log(N*tau/(1-tau))
mult = 1 + eta*tau
assert mult == 2 and 1 <= t <= L-1
assert mult**(t-1) < N**c <= mult**t
print('Theorem 3.1, (8); (11), (29): threshold exponent 9p/32')
print('depth coefficient', c, 't', t, 'L', L, 'multiplier', mult)

# Gaussian norm and conditional inner-product events. Round sqrt(log N) up.
a = isqrt(p)
assert a*a == p and 2*(s+1) <= a//2  # norm deviations (12)-(13)
amin, amax = F(a, 2), 2*a
emin, emax = delta*amin, delta*amax
cross = 3*s*emax
other = max(3*s*amax, cross)
assert other <= F(p, 8)
# A lead > log((N-1)*tau/(1-tau)) suffices for selection.
needed = log((N-1)*tau/(1-tau))
assert amin**2 - other >= F(p, 8) > needed
assert emax**2 <= cross and 2*cross < log(N/2)
assert 2*cross < log(m/2) and 2*emax**2 < log((m-1)/2)
print('Lemma B.3 (pp. 16-17), (18), (19): initial score range <= 12 sqrt(log N)')

# Union bounds: norm tails, two types of conditional normal tails,
# close pairs (difference density <= 1), and no score above one.
eps = F(1, N**5)
assert emin >= F(1, 2) and 4*pi*float(emin)**2 >= 1
close = 2*eps*comb(m, 2)
assert close < F(1, N**3)
# A score is ||e||*G with G ~ N(0,1), so it exceeds 1 with probability at least P(G > 2).
one = erfc(sqrt(2))/2
assert 1/emin <= 2 and one > 0.02
assert F(m, 50) > 3*r  # no exceedance probability < N^-3
print('P(G > 2) =', round(one, 4), '> 0.02')
bad = 4*N*F(1, N**2) + 4*N**2*F(1, N**4) + close + F(1, N**3)
assert bad < F(5, N)
scale = mult**t
lead = min(scale*eps, scale-emax**2)
assert lead >= N**5 > needed
print('Case 2 (34): largest weight >', tau, '>', F(1, 2), 'at scale >= N^10')

# At the first selection, use lower bounds on the increase and upper
# bounds on old noise energy to compare squared SNRs via (6).
step = eta*tau
increase = 2*step*emin**2  # omit the nonnegative squared value term
energy = m*emax**2
ratio_sq_upper = mult**2*energy/(energy+increase)
assert increase > 0 and ratio_sq_upper < mult**2
print('(30), (35) p. 18: noise energy gain >=', increase, '; squared SNR factor <', mult**2)

# Repair: (1+eta*tau)^(L-1)*delta*sqrt(p) <= sqrt(log N)/8 and p >= 64*(sqrt(log N)+1)^2.
# Coefficients of log N; noise-noise scores are bounded by the product of two norms.
c0 = 64
assert p >= c0*(s+1)**2
norm = 1 + F(2, isqrt(c0))  # (13): ||e|| <= norm*delta*sqrt(p)
half = 3*norm*F(1, 8)  # (15) times the scale of the signals
assert (norm*F(1, 8))**2 <= half
gain = 1 - 2*half  # weights <= exp(2*half*log N)/N
assert half == F(15, 32) and gain == F(1, 16) and N**gain.numerator > 2**gain.denominator
print('Repair: p >=', c0, '(sqrt(log N)+1)^2 gives ||e|| <=', norm, 'delta sqrt(p), noise-query scores <=',
      half, 'log N, weights <= N^-(%s)' % gain)

# Fixed depth: L = 10 and delta = sqrt(log N/p)/8. At l = 9 the m = N/2 signal scores of a
# noise query are S*G_i with S = 2^9*||e|| and G_i independent N(0,1). Given the maximum g < S
# of the G_i, the expected sum of the other terms exp(S*(G_i-g)) is at most
# m*phi(g)/((S-g)*Phi(g)), and the winner has weight > 3/4 when all other terms sum to < 1/3.
depth = 10
grow = float(mult)**(depth-1)
tail = lambda x: erfc(x/sqrt(2))/2
logphi = lambda x: -x*x/2 - log(2*pi)/2


def level(v):  # solves m*phi(x)/x = exp(v)
    lo, hi = 1.0, 100.0
    for _ in range(200):
        mid = (lo+hi)/2
        lo, hi = (mid, hi) if log(m) + logphi(mid) - log(mid) > v else (lo, mid)
    return lo


S = grow*sqrt(r)/8*(1-1e-9)  # ||e|| deviates from sqrt(log N)/8 by a factor 1 +- O(sqrt(log N)/N)
lo, hi = level(1), level(-12)
inside = exp(m*log1p(-tail(hi))) - exp(m*log1p(-tail(lo)))  # P(lo <= g <= hi)
others = exp(log(m) + logphi(lo))/((S-hi)*(1-tail(lo)))
noise = exp(log(m) + r/64*(1+1e-9) - S*lo)
prob = inside*(1 - others/(1/3 - noise)) - 4/N
limit = (1-exp(-e))*(1 - 3*e/(grow/(8*sqrt(2)) - 1))  # N -> infinity
assert prob > 0.7 and limit > 0.7
print('Fixed depth', depth, ': selection by l =', depth-1, 'with probability >=', round(prob, 3),
      '; limit', round(limit, 3), '> 0.7')
print('OK')
