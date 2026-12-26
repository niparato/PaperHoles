from fractions import Fraction
from itertools import combinations, product
from math import comb, prod


def bits(count):
    return (count - 1).bit_length()


ell, eps, n, u = 1, 2, 8, 8
universe = range(1, u + 1)
inputs = list(combinations(universe, n))
assert inputs == [tuple(range(1, n + 1))]
starts = {(keys[0],) for keys in inputs}
assert starts == {(1,)}
x, = starts
segments = set()
for keys in inputs:
    assert all(a < b for a, b in zip(keys, keys[1:]))
    points = list(zip(keys, range(1, n + 1)))
    assert points and eps >= 1 and len(points) >= 2 * eps
    (left, first), (right, last) = points[0], points[-1]
    for a, b in product(range(first - eps, first + eps + 1),
                        range(last - eps, last + eps + 1)):
        d0, d1 = a - first, b - last
        for key, rank in points:
            t = Fraction(key - left, right - left)
            error = a + t * (b - a) - rank
            assert 0 <= t <= 1 and error == (1 - t) * d0 + t * d1
            assert abs(error) <= eps
        segments.add(((left, a), (right, b)))

# Nonempty input needs at least one segment; every pair above gives one.
assert segments and ell == 1
actual = len(segments)
assert actual == 25 and bits(actual) == 5
first_factor = comb(u - ell * (2 * eps - 1), ell)
second_factor = comb(n - ell * (2 * eps - 1) - 1, ell - 1)
gaps = [b - a - 1 for a, b in zip(x, x[1:])]
choices = 2 * eps + 1
claimed = first_factor * second_factor * prod(gaps) * choices ** (2 * ell)
assert first_factor == u - 3 == 5 > len(starts)
assert second_factor == prod(gaps) == 1
assert claimed == 25 * (u - 3) == 125 > actual
assert claimed - actual == 100
bound = bits(first_factor) + bits(second_factor) + sum(map(bits, gaps)) + 2 * ell * bits(choices)
assert bound == 9 > bits(actual)
print('first keys: actual, factor:', len(starts), first_factor)
print('PLAs: actual, claimed, excess:', actual, claimed, claimed - actual)
print('bits: fixed length, Corollary 9:', bits(actual), bound)
print('OK')
