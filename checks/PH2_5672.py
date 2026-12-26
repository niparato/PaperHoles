from fractions import Fraction as F
from math import isqrt, log, sqrt
from random import Random

print('Theorem 3.2 p. 6, Eq. (3); pp. 25, 26, 27: C.4 and C.5')
r = (F(1, 4), F(3, 4))  # terminal rewards, worse first
prior = (F(1, 2), F(1, 2))
cu = cp = 1
c = F(1, 2)
assert len(r) == len(prior) == 2 and all(0 < x < 1 for x in r)
assert sum(prior) == 1 and min(prior) > 0
assert cu > 0 and cp > 0 and 0 < c < 1
best = r.index(max(r))
assert best == 1 and r.count(r[best]) == 1
gap = r[best] - r[0]
for a, reward in enumerate(r):
    rollout = prediction = reward
    mean = c * rollout + (1-c) * prediction
    assert mean == reward
    for n in (1, 2, 7):
        q = sum([reward] * n) / n
        assert q == mean
        assert q / n == reward / n  # UCB in (3) divides the mean again
        if n > 1:
            assert q / n < q == reward  # corrected UCB and unchanged PUCB
print('rewards', *r, 'priors', *prior, 'gap', gap)

half = F(1, 2)
frequency = half * (1-c)  # limiting second-half PUCB count / T
quota = frequency / 2
assert 0 < quota < frequency
print('PUCB frequency relative to T:', frequency, 'quota:', quota)

# For T >= Tmin bound (1+n)/T^alpha by 1/Tmin^alpha + k
# under n < k*T^alpha. The squared bonus is (CP P)^2 t/(1+n)^d,
# where alpha*d = 1. Thus T cancels in the lower bound.
Tmin = 64
assert isqrt(Tmin)**2 == Tmin and half*Tmin >= 2
print('minimum T:', Tmin)
for d, k in ((2, F(1, 8)), (1, F(1, 64))):
    scale = isqrt(Tmin) if d == 2 else Tmin
    assert scale**d == Tmin
    assert k <= quota and k * scale <= half * Tmin / 2  # n <= t/2
    denom = F(1, scale) + k
    # (1+n)^d/t <= denom^d / half
    limit = F(1, 2)**2 if d == 2 else F(1, 16)
    assert denom**d / half <= limit
    low2 = (cp * prior[0])**2 / limit
    bonus = isqrt(low2.numerator)
    assert bonus**2 == low2
    low = r[0] + bonus
    # m >= t/2; t^(1-d) is nonincreasing
    coeff = (cp * prior[1])**2 * 2**d
    high2 = coeff * (half*Tmin)**(1-d)
    assert low > r[1] and (low-r[1])**2 > high2
    if d == 2:
        assert coeff == 1 and high2 <= (1-r[1])**2 and low == F(5, 4)
    else:
        assert high2 == F(2, 4) and low == F(9, 4)
    print('d:', d, 'threshold factor:', k, 'denominator limit:', limit,
          'worse score >=', low, 'better bonus squared <=', high2)
    # On the quota event all these PUCB choices would go to the worse leaf.
    assert quota*Tmin >= k*scale and half*Tmin >= k*scale
    # Compare with log base 2 at T=2^(d*j), where roots are exact.
    previous = None
    for j in range(6, 41):
        T = 2**(d*j)
        threshold = k * 2**j
        assert threshold <= quota*T
        ratio = threshold / (d*j)
        if previous is not None:
            assert ratio >= F(3, 2)*previous
        previous = ratio
    print('lower bound / log2(T) at T =', T, ':', ratio)

slope = (cp * prior[0] / gap)**2
assert slope == 1 and slope*Tmin - 1 >= F(Tmin, 64)
print('C.4 squared bound:', slope, '* T - 1; pure PUCB lower bound: T/64')

# Repair: PUCB of (3), UCB with the sample mean (p. 25). The means are exact here,
# so the worse leaf is selected only if its bonus is larger than the gap:
# 1+n < pucb_factor * sqrt(t) for PUCB, n < ucb_factor * ln(t) for UCB.
pucb_factor = cp * prior[0] / gap
ucb_factor = cu**2 / gap**2
assert pucb_factor == 1 and ucb_factor == 4
rng = Random(0)
n, T = 1, 2
while T < 2**18:
    a, b = 1 + n, 1 + T - n
    if rng.random() < c:  # UCB; no ties, ln(T) is transcendental
        worse = sqrt(log(T)) * (1/sqrt(n) - 1/sqrt(T-n)) > gap
    else:  # PUCB: sqrt(T)/2 * (1/a - 1/b) > gap = 1/2 in integers
        worse = b > a and T * (b-a)**2 > (a*b)**2
    n += worse
    T += 1
    assert n <= max(sqrt(T), 1 + 4*log(T))
assert 64 * n**2 >= T
print('repaired order: n(T) <= max(sqrt(T), 1 +', ucb_factor, '* ln T)')
print('one path: T =', T, 'n(T) =', n, 'sqrt(T) =', sqrt(T),
      'share of the better leaf:', round(1 - n/T, 4))
print('OK')
