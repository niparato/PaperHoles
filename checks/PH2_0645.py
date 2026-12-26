"""PH2_0645: system (13) has two solutions from the same initial condition, although a satisfies Assumption 1 and (5)."""
import random

import sympy as sp

p, q = sp.symbols("p q", positive=True)

# h nu_t = (1/2 - p) d_0 + (1/2 + p) d_1. Mass p moves over distance 1 from mu_*, so W2^2 = p and W1 = p.
mean, w2 = sp.Rational(1, 2) + p, sp.sqrt(p)
a = {x: 2 * w2 * (mean - x) for x in (0, 1)}
from_0 = sp.simplify((1 - 2 * p) * a[0] / 2)   # X_0 = 0: w = 1 - 2p and w' = -w a give -2p' = -(1 - 2p) a
from_1 = sp.simplify(-(1 + 2 * p) * a[1] / 2)  # X_0 = 1: w = 1 + 2p and w' = -w a give 2p' = -(1 + 2p) a
rhs = sp.sqrt(p) * (1 - 4 * p**2) / 2
assert sp.simplify(from_0 - rhs) == 0 and sp.simplify(from_1 - rhs) == 0
assert sp.simplify(rhs.subs(p, q**2) - 2 * q * (1 - 4 * q**4) / 4) == 0  # p = q^2 turns it into q' = (1 - 4 q^4) / 4
assert sp.simplify((sp.Rational(1, 2) - p) * a[0] + (sp.Rational(1, 2) + p) * a[1]) == 0  # condition (5)


def rk4(steps):
    y, h = 0.0, 1.0 / steps
    f = lambda v: (1 - 4 * v**4) / 4
    for _ in range(steps):
        k1 = f(y)
        k2 = f(y + h * k1 / 2)
        k3 = f(y + h * k2 / 2)
        k4 = f(y + h * k3)
        y += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return y * y


p1 = rk4(1000)
assert abs(p1 - rk4(2000)) < 1e-12 and p1 > 0
print(f"p(1) = {p1:.4f}")


def w2_line(m, n):
    """W2 between two measures on a grid of [0, 1], given as lists of (point, mass), by the monotone coupling."""
    m, n, total = [list(x) for x in sorted(m)], [list(x) for x in sorted(n)], 0.0
    i = j = 0
    while i < len(m) and j < len(n):
        t = min(m[i][1], n[j][1])
        total += t * (m[i][0] - n[j][0]) ** 2
        m[i][1] -= t
        n[j][1] -= t
        i += m[i][1] <= 1e-15
        j += n[j][1] <= 1e-15
    return total**0.5


def value(m, x):
    return 2 * w2_line(m, [(0.0, 0.5), (1.0, 0.5)]) * (sum(z * c for z, c in m) - x)


rng = random.Random(0)
for _ in range(20000):  # Assumption 1 on random measures: |a| <= 2 and |a(m,x) - a(m',y)| <= 4 W2(m,m') + 2 |x - y|
    pair = []
    for _ in range(2):
        cuts = [rng.random() for _ in range(rng.randint(1, 5))]
        pair.append([(rng.random(), c / sum(cuts)) for c in cuts])
    x, y = rng.random(), rng.random()
    assert abs(value(pair[0], x)) <= 2
    assert abs(value(pair[0], x) - value(pair[1], y)) <= 4 * w2_line(*pair) + 2 * abs(x - y) + 1e-9
print("OK")
