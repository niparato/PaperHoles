from fractions import Fraction as F
from itertools import product

# Follow the two nonzero columns through the differing leaf and its ancestors.
d, p, m = 16, 8, 8
assert d > m > 0 and p > 0 and p & (p - 1) == 0
factors = [[1, 1] + [0] * (d - 2)] + [[1] + [0] * (d - 1) for _ in range(p - 1)]
norm2 = 1
fourth_sum = 1
for factor in factors:
    norm2 *= sum(a * a for a in factor)
    fourth_sum *= sum(a ** 4 for a in factor)
assert all(any(factor) for factor in factors)  # CP and TT ranks are one
assert norm2 == 2 and fourth_sum == 2

# Enumerate each possible pair of fresh uniform hashes, including the leaf.
transition = sum(a == b for a, b in product(range(m), repeat=2))
hit = F(transition, m * m)
assert hit == F(1, m)
q = F(0)
levels = p.bit_length() - 1
for _ in range(levels + 1):
    q += (1 - q) * hit
# The independent relative leaf sign stays fair even after conditioning on hashes
# and all other signs. Compute the complete norm distribution.
dist = {0: q / 2, 2: 1 - q, 4: q / 2}
assert sum(dist.values()) == 1
mean = sum(F(x) * prob for x, prob in dist.items())
variance = sum((x - mean) ** 2 * prob for x, prob in dist.items())
bound = F(3, m) * norm2 ** 2
lemma_bound = F(2 * norm2 ** 2 + fourth_sum, m)
gap = variance - bound
assert mean == norm2 and variance == 4 * q
assert variance > bound and variance > lemma_bound
assert q == 1 - (1 - hit) ** (levels + 1)
# At L=m, Bernoulli's inequality applied to (1+1/m)^m >= 2
# gives variance at least 2, so no fixed C/m can bound the family.
assert (1 + F(1, m)) ** m >= 2

# Small p: Z = (e1+e2) x (e1+e2) with p = m = d = 2, over all hash and sign tables.
# A node maps u x v to the circular convolution of a CountSketch of u and a CountSketch of v.
tables = [(h, s) for h in product((0, 1), repeat=2) for s in product((1, -1), repeat=2)]


def countsketch(v, table):
    return [sum(s * a for a, h, s in zip(v, *table) if h == bucket) for bucket in (0, 1)]


images = [countsketch(countsketch((1, 1), leaf), half) for leaf, half in product(tables, repeat=2)]
norms = [(u[0] * v[0] + u[1] * v[1]) ** 2 + (u[0] * v[1] + u[1] * v[0]) ** 2
         for u, v in product(images, repeat=2)]
small_mean = F(sum(norms), len(norms))
small_variance = F(sum(x * x for x in norms), len(norms)) - small_mean ** 2
small_bound = F(3, 2) * 4 ** 2
assert small_mean == 4 and small_variance > small_bound


# p = 2 and any m >= 2: after the leaf and the hash of the node, the buckets of the two columns of
# one mode differ by D, which is 0 with probability 1-(1-1/m)^2 and otherwise uniform. Up to a shift
# and a sign the sketch is e_0 + s e_D + t e_E + s t e_(D+E) with independent fair signs s and t.
def two_mode_variance(k):
    zero = 1 - (1 - F(1, k)) ** 2
    weight = [zero] + [(1 - zero) / (k - 1)] * (k - 1)
    first = second = F(0)
    for D, E, s, t in product(range(k), range(k), (1, -1), (1, -1)):
        v = [0] * k
        for bucket, sign in ((0, 1), (D, s), (E, t), ((D + E) % k, s * t)):
            v[bucket] += sign
        x = sum(a * a for a in v)
        first += weight[D] * weight[E] / 4 * x
        second += weight[D] * weight[E] / 4 * x * x
    return second - first ** 2


assert two_mode_variance(2) == small_variance
for k in range(2, 31):
    lower = F(72, k) + F(8, k ** 2) - F(40, k ** 3) + F(8, k ** 4)
    # lower - 48/m = (8/m^4)(3m^3 + m^2 - 5m + 1), which is positive for every m >= 2.
    assert two_mode_variance(k) >= lower > F(3, k) * 4 ** 2
# p >= 4: the leaves alone give a variance of at least ((1+1/m)^p - 1) ||Z||_F^4 >= (p/m) ||Z||_F^4.
assert all((1 + F(1, k)) ** r - 1 >= F(r, k) > F(3, k) for r in (4, 8, 16) for k in range(1, 201))

# Weaker bound: constants of one leaf and one node for m = 2, over all tables and small integer y.
for y in product(range(-2, 3), repeat=2):
    total = sum(sum(a * a for a in countsketch(y, table)) ** 2 for table in tables)
    assert total <= (1 + F(2, 2)) * sum(a * a for a in y) ** 2 * len(tables)
for y in product(range(-2, 3), repeat=4):
    total = 0
    for one, two in product(tables, repeat=2):
        rows = countsketch(y[:2], two), countsketch(y[2:], two)
        grid = [countsketch(column, one) for column in zip(*rows)]
        total += ((grid[0][0] + grid[1][1]) ** 2 + (grid[0][1] + grid[1][0]) ** 2) ** 2
    assert total <= (1 + F(6, 2) + F(4, 4)) * sum(a * a for a in y) ** 2 * len(tables) ** 2


def factor_in_brackets(r, k):
    return (1 + F(2, k)) ** r * (1 + F(6, k) + F(4, k * k)) ** (r - 1) - 1


assert variance <= factor_in_brackets(p, m) * norm2 ** 2
assert small_variance <= factor_in_brackets(2, 2) * 4 ** 2
for r in (2, 4, 8, 16, 32):
    assert abs(factor_in_brackets(r, 1000 * r) / F(8 * r - 6, 1000 * r) - 1) < F(1, 100)

print(f'd={d}, p=m={p}; norm squared={norm2}, fourth sum={fourth_sum}')
print(f'q={q}; mean={mean}; variance={variance}; bound={bound}; gap={gap}')
print(f'Lemma 9 bound={lemma_bound}')
print(f'p=m=2, Z=(e1+e2)x(e1+e2): mean={small_mean}; variance={small_variance}; bound={small_bound}')
print('OK')
