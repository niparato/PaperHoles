from itertools import combinations, product


def phi(X):
    return all(u == v for u in X for v in X)


def G(X, y):
    return phi(X) and (not X or y in X)


print('Definition 1.1; Theorem 3.1; Definition 3.3; Theorem 3.6; padding p. 11')
# The relation only tests emptiness, equality and membership. Two distinct
# members already witness rejection, regardless of any further points.
M = range(-1, 2)
inputs = [frozenset(c) for r in range(len(M) + 1) for c in combinations(M, r)]
empty = frozenset()
domain = [X for X in inputs if phi(X)]
for X in inputs:
    assert any(G(X, y) for y in M) == phi(X) == (len(X) <= 1)
for y in M:
    fiber = {X for X in inputs if G(X, y)}
    assert fiber == {empty, frozenset([y])}
    print(y, 'preimages:', len(fiber))

# Rank two sees the number of marked points truncated at two. Check
# every possible nonempty middle block and both optional contexts.
counts = range(3)
for left, middle, right in product(counts, repeat=3):
    if middle:
        doubled = min(2, middle + middle)
        total = min(2, left + doubled + right)
        assert doubled == 2 and not phi(range(total))
print('minimum marked points after doubling:', min(2 * n for n in counts if n))

# Represent the affine expressions z and z+1 by (slope, intercept).
z = (1, 0)
shift = (z[0], z[1] + 1)
slope, offset = (b - a for a, b in zip(z, shift))
assert slope == 0 and offset != 0  # no integer first coordinate can be fixed
assert {x + offset for x in empty} == empty
print('first coordinate displacement:', offset)
for x, y in product(M, repeat=2):
    assert (x < y) == (x + offset < y + offset)

for d in range(3):
    tuples = list(product(M, repeat=d))
    restricted = [t for t in tuples if all(y in empty for y in t)]
    assert restricted == ([()] if d == 0 else [])
    # Padding the empty tuple without constraints leaves every tuple.
    padded = [() + tail for tail in tuples]
    fixed = [t for t in padded if tuple(y + offset for y in t) == t]
    print('arity', d, 'unconstrained pads', len(padded), 'fixed', len(fixed))
    if d:
        assert not fixed and len(padded) > 1
    else:
        assert padded == [()]
        assert len(domain) == len(M) + 1 > 2
        print('empty tuple preimages on sample:', len(domain))
print('OK')
