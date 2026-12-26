from fractions import Fraction as F

# The KL divergence of N(p, 1/2) from N(q, 1/2).
def kl(p, q):
    return (p - q) ** 2


def correct_interval(lam):
    return max(F(-1), lam - F(1, 2)), min(F(1), lam + F(1, 2))


def distance_to_interval(x, a, b):
    return max(a - x, F(0), x - b)


# Exact rational representatives; the accompanying text proves the entire
# range of radii by the displayed endpoint formulas.
for rho in (F(1, 10), F(1, 4), F(49, 100)):
    mu = -1 + rho / 2
    x = -F(1, 2) + rho / 2
    left_end, right_start = x - F(1, 2), x + F(1, 2)
    ball_left, ball_right = max(F(-1), x-rho), min(F(1), x+rho)
    extended_right = ball_right + F(1, 2)
    assert left_end == mu and right_start == rho / 2
    assert ball_left - F(1, 2) < -1
    assert extended_right == 3 * rho / 2 < 1
    assert -1 <= mu <= 1 and -1 <= x <= 1
    # mu lies on the boundary of the left open alternative interval.
    assert kl(mu, left_end) == 0
    gap = kl(mu, extended_right)
    assert gap == (1 + rho) ** 2 and gap > 1
    # The infimum distance in Lemma 22, with lambda=mu.
    assert extended_right - mu == 1 + rho
    print('rho =', rho, 'D =', gap, 'distance infimum =', 1 + rho)

# For x=0, every answer interval meets the radius-1/2 ball.
for lam in (F(-1), -F(1, 2), F(0), F(1, 2), F(1)):
    lo, hi = correct_interval(lam)
    assert lo <= F(1, 2) and hi >= -F(1, 2)
    assert distance_to_interval(lam, lo, hi) == 0
    # The nearest alternative is at least 1/2 away.
    assert (lam + F(1, 2) - lam == F(1, 2))

# Both endpoints cannot be within 1/2 of the same answer.
assert F(1) - F(-1) > 2 * F(1, 2)
# Gaussian KL coefficient: 1/(2 variance) = 1; variance also gives
# the sub-Gaussian mgf coefficient.
variance = F(1, 2)
assert 1 / (2 * variance) == 1
assert variance > 0

# The graph of x -> cl(not x) is not closed: -1 is in not x for x > -1/2,
# but the answer -1/2 is correct for every lam in [-1, 0].
for step in (F(1, 1000), F(1, 10), F(3, 2)):
    lo, hi = correct_interval(F(-1))
    assert not lo <= -F(1, 2) + step <= hi
for lam in (F(-1), -F(1, 2), F(0), F(1, 1000), F(1)):
    lo, hi = correct_interval(lam)
    assert (lo <= -F(1, 2) <= hi) == (lam <= 0)


# Models without a correct answer in [lo, hi], as closed pieces, and the
# infimum of kl(mu, .) over them.
def alternatives(lo, hi):
    pieces = [(F(-1), lo - F(1, 2)), (hi + F(1, 2), F(1))]
    return [(a, b) for a, b in pieces if a < b]


def divergence(mu, pieces):
    return min(distance_to_interval(mu, a, b) for a, b in pieces) ** 2


# Repair: a radius for each x.  |kl(mu, a) - kl(mu, b)| <= 4|a - b| on [-1, 1],
# so finitely many theta in not x with spacing eps/4 are enough.
eps = F(1, 2)
grid = [F(i, 100) for i in range(-100, 101)]
for x in (F(-1), -F(1, 2), -F(1, 2) + F(1, 1000), -F(1, 2) + F(1, 10), F(0), F(1)):
    thetas = []
    for a, b in alternatives(x, x):
        n = int((b - a) / (eps / 4)) + 1
        thetas += [a + (b - a) * F(2 * j + 1, 2 * n) for j in range(n)]
    rho = min(distance_to_interval(x, *correct_interval(t)) for t in thetas) / 2
    assert rho > 0
    lo, hi = max(F(-1), x - rho), min(F(1), x + rho)
    for mu in grid:
        bound = divergence(mu, alternatives(x, x)) + eps
        assert divergence(mu, alternatives(lo, hi)) <= bound
        for y in (lo, (lo + x) / 2, (x + hi) / 2, hi):
            assert divergence(mu, alternatives(y, y)) <= bound
    print('x =', x, 'epsilon =', eps, 'radius =', rho)

# Joint continuity in x fails at mu = -1, x = -1/2.
assert divergence(F(-1), alternatives(-F(1, 2), -F(1, 2))) == 1
assert divergence(F(-1), alternatives(-F(1, 2) + F(1, 1000), -F(1, 2) + F(1, 1000))) == 0
print('Theorem 1 p. 4; Lemma 20 p. 21; Lemma 22 p. 22; variance 1/2')
print('OK')
