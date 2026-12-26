from fractions import Fraction as F
from math import exp, log

K, n, d = 1, 9000, 180000
eps, alpha, beta = F(1, 4), F(1, 20), F(1, 20)
base, shift, noise = F(1, 2), F(45, 100), F(1, 100)
threshold = 9 * log(5 / alpha) / (2 * beta**2)
assert K >= 1 and eps > 0 and 0 < alpha < 1 and 0 < beta < 1
assert threshold <= n and d == 20 * n
assert d * F(1, d) == 1 and noise > 0
print('Theorem 3.4 p. 5; Algorithm 1 line 24 and Lemma D.1 proof p. 14')
print(K, n, d, d // n, float(eps), float(alpha), float(beta), f'{threshold:.3f}')
print(float(base), float(shift), float(noise), float(2 * noise))

# Both signs and both types of coordinate; extrema occur at noise endpoints.
ordinary = [base - noise, base + noise]
intervals = []
for sign in (-1, 1):
    special = [x + sign * shift for x in ordinary]
    intervals.append(special)
    support = ordinary + special
    assert 0 <= min(support) <= max(support) <= 1
    midpoint = (min(support) + max(support)) / 2
    radius = max(abs(x - midpoint) for x in support)
    assert radius < eps and max(support) - min(support) < 2 * eps  # one cube covers all tasks
    print(float(abs(midpoint - base)), float(midpoint), float(radius))
opt = F(1)
target = (1 - exp(-1)) * (opt - K * beta)
print(f'{target:.6f}', float(1 - alpha))

# With weight w on tasks with J=j, the average is at distance at least
# shift*(1-w) - 2*noise from a fresh one. Three distinct j need disjoint weights.
weight = (shift - 2 * noise - eps) / shift
assert 3 * weight > 1 and F(2, d) < target
s1 = n if radius <= eps else 0
s2_max = n - 3 + min(3, 1 // weight)  # once three values of J occur
assert s1 > s2_max
print(float(weight), 2 / d, s1, s2_max)

# d=3: every task is averaged; Hoeffding for three weights with mean 1/3.
exponent = 2 * n * (weight - F(1, 3))**2
assert exponent == 80 and 3 * exp(-exponent) < alpha
print(3, exponent, 3 * exp(-exponent))

# Any center computed from the sample, averaged over fair signs.
separation = min(intervals[1]) - max(intervals[0])
assert separation > 2 * eps
seen = F(n, d)
upper = seen + (1 - seen) / 2
required = (1 - alpha) * target
assert upper < required
print(float(separation), float(2 * eps), float(upper), f'{required:.6f}')

# One-state MDP, horizon one, discount 1/2: no policy exceeds the loss allowed by Theorem 3.7.
steps = 1 + F(1, 2)
loss, allowed = (shift + 2 * noise) * steps, 2 * eps * steps
assert loss < allowed
print('Theorem 3.7:', float(loss), float(allowed))

# Repair. Vapnik-Chervonenkis: P(sup |sample - true| > t) <= 8 s exp(-n t^2/32), here with
# t = beta/4 and s <= (n+1)^(2Kd), since an axis has at most n(n+1)/2 + 1 traces of intervals.
const = 32 * 4**2
assert const == 512
assert all(m * (m + 1) // 2 + 1 <= (m + 1)**2 for m in range(1, 1000))
for k, dim, a, b in ((1, 1, .05, .05), (1, 3, .05, .05), (3, 2, .01, .1)):
    m = 1
    while m < const / b**2 * (2 * k * dim * log(m + 1) + log(8 / a)):
        m += m // 100 + 1
    assert log(8) + 2 * k * dim * log(m + 1) - m * b**2 / const <= log(a)
total, allowed = (2 - exp(-1)) / 4, 1 - exp(-1)  # multiples of beta, K=1
assert total < allowed
print(const, f'{total:.4f} {allowed:.4f}')
print('OK')
