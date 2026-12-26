from fractions import Fraction
from math import e, erfc, exp, isclose, log, sqrt

print('Corollary 2.4, pp. 2-3; Definition 4.1, Proposition 4.2, Theorem 4.3, (19), p. 7; Lemma C.1, (55), p. 24')
M = d = variance = delta = 1
means = (-1, 1)
assert d == len((means[0],)) and variance == 1 and delta > 0
assert all(-M <= mu <= M for mu in means)
assert len(set(means)) == 2  # finite, hence compact
lo, hi = means
cross = Fraction(lo + hi, 2)
# sqrt(p_lo p_hi) is the density at mean cross times this affinity.
shift = Fraction((hi - lo)**2, 8 * variance)
affinity = exp(-shift)
D2 = 1 - affinity
D = sqrt(D2)
mid_norm2 = (2 + 2 * affinity) / 4
assert 0 < D2 < 1 and mid_norm2 == 1 - D2 / 2 < 1


def Phi(x):
    return erfc(-x / sqrt(2)) / 2


T = Phi((cross - lo) / sqrt(variance)) - Phi((cross - hi) / sqrt(variance))
assert cross == 0 and isclose(T, 2 * Phi(1) - 1)
print('affinity exponent', -shift, 'D^2', D2, 'midpoint norm squared', mid_norm2, 'T', T)
# At eta=D both points occur. No single center works, even outside
# the class (midpoint norm above); two centers always suffice.
ball = [mu for mu in means if sqrt(1 - exp(-(mu-lo)**2/(8*variance))) <= D]
cover = len(ball)
assert cover == len(means) and D / 2 < D

previous = None
# Compare in the large-n regime: at n=16 the TV upper bound
# still exceeds the theorem's scale with unit prefactor.
for n in (16, 32, 64, 256, 1024):
    # Infimum on epsilon <= D; epsilon > D costs at least D^2.
    A = log(cover) / n
    assert 0 < A < D2
    eps = sqrt(A)  # representative of the rate in (19)
    assert 0 < eps / 4 < eps < D
    exponent = 1 + (2 + delta) / log(max(log(1 / eps), e))
    tv_scale = A ** exponent
    # Independent unit-variance observations, each with weight 1/n.
    weight = Fraction(1, n)
    mean_var = n * weight**2 * variance
    assert mean_var == Fraction(1, n)
    errors = []
    for mu in means:
        mean = n * weight * mu
        probs = (Phi(-mean / sqrt(mean_var)), Phi(mean / sqrt(mean_var)))
        assert isclose(sum(probs), 1)
        errors.append(sum(p for out, p in zip(means, probs) if out != mu))
    q = max(errors)
    assert all(isclose(p, Phi(-sqrt(n))) for p in errors)
    assert 0 < q <= exp(-n / 2)
    # H is either zero or D, so (55) counts exactly wrong choices.
    tail = max((1 - p) * (0 >= eps / 4) + p * (D >= eps / 4) for p in errors)
    assert tail == q < Fraction(1, 2)
    risks = T**2 * q, D2 * q
    ratios = risks[0] / tv_scale, risks[1] / A
    if n == 16:
        assert ratios[0] > 1 and 0 < ratios[1] < 1
    else:
        assert all(0 < r < 1 for r in ratios)
        assert all(r < old for r, old in zip(ratios, previous))
    previous = ratios
    print(n, 'TV and H risk upper bounds', risks, 'lower scales', tv_scale, A,
          '(55)', tail, '< 1/2', 'ratios', ratios)

# Connected classes: two laws at Hellinger distance r <= 1/(2 sqrt n).
for n in (1, 2, 16, 256):
    r2 = Fraction(1, 4 * n)
    # 1 - H^2 multiplies over independent observations.
    assert 1 - (1 - r2)**n <= n * r2 == Fraction(1, 4)
# By (1) the products have TV <= sqrt(2/4), so Le Cam's constant is positive.
print('two-point constant', (1 - sqrt(Fraction(1, 2))) / 4)


def rate(L, slack):
    # -log of y**(1 + (2 + slack)/log(max(L, e))) for L = log(1/y)
    return L * (1 + (2 + slack) / log(max(L, e)))


# Two-point rate at y = r with slack delta' = delta/2, against the theorem's
# rate at y = r*(1 + log(1/r))**((d + 1)/2): the ratio stays above a constant.
ratios = [rate(L - (d + 1) / 2 * log(1 + L), delta) - rate(L, delta / 2)
          for L in (log(2) * 1.1**j for j in range(200))]
assert min(ratios) > -4 and ratios[-1] > 0
assert all(a < b for a, b in zip(ratios[100:], ratios[101:]))
print('log(two-point rate / theorem rate): least', min(ratios), 'last', ratios[-1])
print('OK')
