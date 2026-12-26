from bisect import bisect_left
from collections import Counter
from fractions import Fraction as F
from random import Random


rng = Random(4486)


def tree(n, d, labels):
    # Only order matters: use population ranks 1,...,n, with endpoints 0,n+1.
    sample = sorted(rng.sample(range(1, n + 1), 2 * d**2))
    split, value = sample[1::2], sample[::2]
    assert set(split).isdisjoint(value) and len(set(sample)) == 2 * d**2
    cuts = []

    def grow(s, v, depth):
        if not depth:
            assert len(s) == len(v) == d
            return [F(sum(labels[i] for i in v), len(v))]
        axis = rng.choice(range(1))
        assert axis == 0
        t = s[len(s) // 2 - 1]
        cuts.append(t)
        a, b = bisect_left(s, t) + 1, bisect_left(v, t)
        assert 2 * a == len(s) and 2 * b == len(v)
        return grow(s[:a], v[:b], depth - 1) + grow(s[a:], v[b:], depth - 1)

    averages = grow(split, value, d.bit_length() - 1)
    cuts.sort()
    assert len(averages) == len(cuts) + 1 == d

    def leaf(x):
        return bisect_left(cuts, x)

    counts = Counter(leaf(i) for i in range(1, n + 1))
    assert len(counts) == d and min(counts.values()) >= d and sum(counts.values()) == n

    def kernel(x, y):
        return F(int(leaf(x) == leaf(y)), counts[leaf(x)])

    def leafwise(p, q):
        # sum_L (p(L)-q(L))^2/N_L and T = sum_L |p(L)-q(L)| for measures given as {point: weight}.
        diff = [F(0)] * d
        for i, w in p.items():
            diff[leaf(i)] += w
        for i, w in q.items():
            diff[leaf(i)] -= w
        return sum(c**2 / counts[j] for j, c in enumerate(diff)), sum(map(abs, diff))

    return kernel, leafwise, F(max(counts.values()), n)


def random_measure(n):
    points = Counter(rng.randrange(n + 2) for _ in range(5))
    return {i: F(m, 5) for i, m in points.items()}


print('Theorem 3.4(c), p. 4; Eq. (1), p. 2; assumptions p. 16; proof p. 18')
tolerance = F(1, 4)
gap = (1 - tolerance) - (0 + tolerance)
assert gap == F(1, 2)
epsilon = F(1, 2)
for n in (2, 31, 32, 511, 512, 8192, 131072):
    d = 1
    while 2 * (2 * d)**4 <= n:
        d *= 2
    assert 2 * d**4 <= n < 2 * (2 * d)**4
    assert F(2 * d**2, n) <= F(1, d**2) and F(d, n) <= F(1, 2 * d**3)
    labels = {i: rng.randrange(2) for i in range(1, n + 1)}
    forest, leafwise, shares = zip(*(tree(n, d, labels) for _ in range(2)))

    def k(x, y):
        return sum(t(x, y) for t in forest) / len(forest)

    x, y = 0, n + 1
    assert x != y
    assert all(0 <= k(i, j) <= F(1, d) for i in (x, y) for j in (x, y))
    mmd2 = k(x, x) + k(y, y) - 2 * k(x, y)
    bound = F(2, d)
    assert 0 <= mmd2 <= bound
    mu, nu = {x: F(1)}, {y: F(1)}
    # Squared norm of the difference of evaluation functionals, in leaf coordinates.
    dual2 = sum(f(mu, nu)[0] for f in leafwise) / len(forest)
    assert dual2 == mmd2
    if d > 1:
        assert k(x, y) == 0 and dual2 > 0
        # Minimum squared norm for endpoint gap 1/2.
        assert gap**2 / dual2 >= F(d, 8)
    print(f'n={n} d={d} MMD^2={mmd2} bound={bound}')
    if d > 2 / epsilon**2:
        assert mmd2 <= bound < epsilon**2 and x != y
        print(f'endpoint gap >= {gap}, squared norm >= {gap**2 / dual2} >= {F(d, 8)}')

    # Repair: n MMD^2 >= mean of T_b^2, with MMD^2 from the definition on p. 4,
    # for random pairs of measures and, last, for the two point masses.
    def mean(p, q):
        return sum(v * w * k(i, j) for i, v in p.items() for j, w in q.items())

    for p, q in [(random_measure(n), random_measure(n)) for _ in range(20)] + [(mu, nu)]:
        square = mean(p, p) - 2 * mean(p, q) + mean(q, q)
        terms, T = zip(*(f(p, q) for f in leafwise))
        lower = sum(t**2 for t in T) / len(T)
        assert square == sum(terms) / len(terms) and n * square >= lower
    print(f'  repair: n*MMD^2={float(n * square):.2f} >= {lower}; largest leaf share {float(max(shares)):.3f}')
print('OK')
