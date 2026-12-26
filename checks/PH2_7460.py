from functools import lru_cache
from itertools import combinations, product


# Ordered names, all with the sole binary label. Values are truth tables.
C, D, E = 'c', 'd', 'de'
X, Y = C + D, C + E
bits = range(2)


def states(world, fixed):
    assert len(set(world)) == len(world) and fixed.keys() <= set(world)
    assert all(b in bits for b in fixed.values())
    return [dict(zip(world, row)) for row in product(bits, repeat=len(world))
            if all(row[world.index(k)] == b for k, b in fixed.items())]


def key(world, state):
    return tuple(state[k] for k in world)


def table(world, fn):
    return {key(world, s): fn(**s) for s in states(world, {})}


f = table(X, lambda c, d: d)
g = table(Y, lambda c, d, e: (1-c)*d + c*e)


def action(world, a, target, image, fixed):
    # Source unassigned; the target may fix the base. All labels agree.
    assert image in combinations(target, len(world))
    assert set(a) == {key(world, s) for s in states(world, {})}
    assert set(a.values()) <= set(bits)
    return {key(target, t): a[key(image, t)] for t in states(target, fixed)}


for world, a in [(X, f), (Y, g)]:
    assert action(world, a, world, tuple(world), {}) == a

# The two witnesses land in E, with identity on C and on the E side.
for t in states(C, {}):
    image = tuple(C + ('d' if t['c'] == 0 else 'e'))
    left = action(X, f, Y, image, t)
    right = action(Y, g, Y, tuple(Y), t)
    assert left == right
    print(t, 'd ->', image[-1], left, '=', right)


def essential(a):
    return {i for row, value in a.items() for i, b in enumerate(row)
            if a[row[:i] + (1-b,) + row[i+1:]] != value}


for world, a, expected in [(X, f, 'd'), (Y, g, 'cde')]:
    coords = essential(a)
    assert {world[i] for i in coords} == set(expected)
    print(world, 'essential:', len(coords), expected)
assert len(essential(f)) != len(essential(g))

# Drop positions outside the union of the two images in a common target.
# No pair of embeddings makes the two flattened representatives equal.
m, n = len(X), len(Y)
for size in range(max(m, n), m+n+1):
    target = tuple(range(size))
    for i, j in product(combinations(target, m), combinations(target, n)):
        if set(i) | set(j) != set(target):
            continue
        left = action(X, f, target, i, {})
        right = action(Y, g, target, j, {})
        assert essential(left) == {i[k] for k in essential(f)}
        assert essential(right) == {j[k] for k in essential(g)}
        assert left != right


def fix_first(a, bit):
    half = len(a) // 2
    return a[half*bit:half*(bit+1)]


# Coarser relation of the repair at the empty base. A table lists the values in
# the order of the assignments. Each node of the decision tree is the next name
# of the left side, of the right side, or of both, and this choice may depend on
# the values fixed before.
@lru_cache(None)
def related(a, b):
    if len(a) == len(b) == 1:
        return a == b
    return any(all(related(fix_first(a, bit) if l else a,
                           fix_first(b, bit) if r else b) for bit in bits)
               for l, r in [(1, 1), (1, 0), (0, 1)] if len(a) > l and len(b) > r)


# The same for elements of N(N(A))(0): the first m names of a and the first n
# names of b are the outer ones, and the inner classes are compared at the leaves.
@lru_cache(None)
def related_inputs(a, m, b, n):
    if m == n == 0:
        return related(a, b)
    return any(all(related_inputs(fix_first(a, bit) if l else a, m-l,
                                  fix_first(b, bit) if r else b, n-r) for bit in bits)
               for l, r in [(1, 1), (1, 0), (0, 1)] if m >= l and n >= r)


F, G = tuple(f.values()), tuple(g.values())
assert related_inputs(F, 1, G, 1) and related(F, G)
assert not related((0,), (1,)) and not related((0, 1), (1, 0))
print('coarser relation: the two outputs are equal')

# All tables with at most 3 names: this is an equivalence relation, and equal
# inputs have equal flattened outputs.
tables = [(k, a) for k in range(4) for a in product(bits, repeat=2**k)]
row = {a: {b for _, b in tables if related(a, b)} for _, a in tables}
assert all(a in row[a] and all(row[a] == row[b] for b in row[a]) for a in row)
for (k, a), (l, b) in product(tables[:22], tables):
    for m, n in product(range(k+1), range(l+1)):
        assert related(a, b) or not related_inputs(a, m, b, n)

print('OK')
