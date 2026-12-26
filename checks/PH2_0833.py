from fractions import Fraction as F
from math import erf, exp, inf, log, pi, sqrt

# Example: d = 1, phi(x) = x, L = 1, classes c = -1, +1 with prior 1/2 in both domains.
kappa, beta, eps = F(1, 100), F(1, 2), F(1, 10000)
point, shift, var = F(2, 25), F(1, 200), F(1, 2500)
support = [c * point - shift for c in (-1, 1)]
query = [c * point + shift for c in (-1, 1)]


def sgn(x):
    return 1 if x >= 0 else -1


def G(x):  # generator
    return x - kappa * sgn(x - point * sgn(x))


def R(x):  # repairer
    return x + F(sgn(x), 10000)


def h(x):  # classifier
    return (0.99, 0.01) if x >= 0 else (0.01, 0.99)


def kl(p, q):
    return sum(a * log(a / b) for a, b in zip(p, q))


def moments(centres):
    """Mean and variance of a domain, Eq. (4) with prior 1/2."""
    mu = sum(centres) / 2
    return mu, sum(var + (m - mu) ** 2 for m in centres) / 2


def falls(m):
    """How far the variance of x ~ N(m, var) lies above that of G(x), and the same for the second
    moment about m of clean and generated samples pooled, both in units of kappa^2.
    (The pooled variance falls by at least as much as this second moment.)"""
    m, s, k, p = float(m), sqrt(var), float(kappa), float(point)
    edges, moves = [-inf, -p, 0.0, p, inf], [k, -k, k, -k]  # G(x) = x + move on each piece
    cdf = [(1 + erf((e - m) / (s * sqrt(2)))) / 2 for e in edges]
    pdf = [exp(-((e - m) / s) ** 2 / 2) / (s * sqrt(2 * pi)) for e in edges]
    mean = sum(v * (cdf[i + 1] - cdf[i]) for i, v in enumerate(moves))
    cross = sum(v * s * s * (pdf[i] - pdf[i + 1]) for i, v in enumerate(moves))
    return (mean ** 2 - k ** 2 - 2 * cross) / k ** 2, (-k ** 2 - 2 * cross) / 2 / k ** 2


# Right side of (15). The bracket is negative, so the right side decreases in t.
(mu_s, sig_s), (mu_q, sig_q) = moments(support), moments(query)
gap = (mu_s - mu_q) ** 2
bracket = gap - 2 * kappa + sig_s + sig_q - 2 * kappa ** 2
last = 2 * eps


def right(t):
    return float(bracket) * (1 - exp(-t * float(beta))) + float(last)


assert bracket == F(-13, 2000) and right(1) < 0  # a squared distance is nonnegative

# Lemmas 1 and 2 on an exact grid with the break points of G. For all x: G adds kappa on [0, 2/25),
# subtracts kappa < 2/25 from 2/25 on, and is mirrored for x < 0, so the sign is kept.
grid = [F(i, 1000) for i in range(-500, 501)]
grid += [b + e for b in (-point, F(0), point) for e in (F(1, 10 ** 9), -F(1, 10 ** 9))]
assert kappa < point
assert all(abs(R(x) - x) == eps for x in grid)
assert all(abs(G(x) - x) == kappa and G(x) != 0 and sgn(G(x)) == sgn(x) for x in grid)
change = [falls(m) for m in support + query]
own, pooled = min(a for a, _ in change), min(b for _, b in change)
assert own > 2 and pooled > 1

# Objective (14) for the embeddings a*x, and the generator objective (10) with M = 1 - cos.
kept, changed = kl(h(1), h(1)), kl(h(-1), h(1))
values = {-sgn(a * x) * sgn(a * G(x)) + kl(h(G(x)), h(x)) for a in (F(1), F(1, 3)) for x in grid if x}
assert kept == 0 and values == {-1} and 0 - kept > 2 - changed
# The identity generator has margin 0 and the same value.
assert {-sgn(x) * sgn(x) + kl(h(x), h(x)) for x in grid if x} == {-1}
separation = min(support[1] - support[0], query[1] - query[0])
assert separation > 2 * kappa

print(f'kappa = {kappa}; beta = {beta}; eps_p = {eps}')
print(f'points = +-{point}; shift = {shift}; class variance = {var}')
print(f'class means: support {support[0]}, {support[1]}; query {query[0]}, {query[1]}')
print(f'domain means {mu_s}, {mu_q}; domain variances {sig_s}, {sig_q}')
print(f'bracket = {gap} - {2 * kappa} + {sig_s + sig_q} - {2 * kappa ** 2} = {bracket}; last term {last}')
print(f'right side for t = 1: {right(1):.7f}; for t = 2: {right(2):.7f}')
print(f'margin {abs(G(F(0)))}; class variance falls by at least {own:.3f} kappa^2, pooled {pooled:.3f} kappa^2')
print(f'classifier {h(1)}; KL {kept} if the label is kept, {changed:.2f} if it changes; objective (14) = {values.pop()}')
print(f'class separation {separation} > {2 * kappa}')
print('OK')
