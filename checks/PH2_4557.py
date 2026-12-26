from fractions import Fraction as F
from itertools import product
from math import exp, log, log1p

print('Theorem 4.2 p. 7; Algorithm 1 p. 16; A3.6 Eq. (30) p. 20; Step 4 p. 21')
G = {-1, 1}
X = set(product(G, repeat=2))
incidence = {y: {0, y} for y in G}
M = set.union(*incidence.values())
concepts = {}
for bits in product((False, True), repeat=len(M)):
    attrs = {a for a, b in zip(sorted(M), bits) if b}
    extent = frozenset(y for y in G if attrs <= incidence[y])
    concepts[extent] = M.intersection(*(incidence[y] for y in extent))
levels = []
remaining = set(concepts)
while remaining:
    level = {a for a in remaining if not any(a < b for b in remaining)}
    levels.append(level)
    remaining -= level
assert len(levels) == 3 and levels[-1] == {frozenset()}
scale = 10
features = [{(y, z): (scale*z, y) for y, z in X}]
features.append({x: (v[-1],) for x, v in features[0].items()})
assert max(features[0][x][0] for x in X) - min(features[0][x][0] for x in X) == 2*scale
print('scale', scale, 'separation', 2*scale)


def sse(f, cluster):
    cost = 0
    for coords in zip(*(f[x] for x in cluster)):
        mean = F(sum(coords), len(cluster))
        cost += sum((v-mean)**2 for v in coords)
    return cost


# Units of log 2; all entropy arguments here are powers of two.
def bits(n):
    assert n > 0 and n & (n-1) == 0
    return n.bit_length()-1


groups, attributes, info, lattice, densities = [], [], [], [], []
for i, f in enumerate(features):
    level = levels[i]
    groups.append({y: set().union(*(a for a in level if y in a)) for y in G})
    attributes.append(set.union(*(concepts[a] for a in level)))
    assert attributes[i] == ({0} if not i else M)
    assert all(groups[i][y] == (G if not i else {y}) for y in G)
    # Assign each distinct point to its nearest center, resolving ties consistently.
    partitions = []
    for mask in product((0, 1), repeat=len(X)):
        a = {x for x, b in zip(sorted(X), mask) if b}
        if min(X) in a and a != X:
            partitions.append((sse(f, a)+sse(f, X-a), a))
    cost, a = min(partitions, key=lambda p: p[0])
    assert sum(c == cost for c, _ in partitions) == 1
    assert a == {x for x in X if x[1-i] == -1} and cost == (4, 0)[i]
    density = F(sum(len({y for y, z in k}) for k in (a, X-a)), len(G))
    densities.append(density)
    target = F(sum(map(len, level)), len(level))
    assert density == target == 2-i and all(d > target for d in densities[:i])
    h = sum(F(bits(sum(f[u] == f[x] for u in X)) -
              bits(sum(f[u] == f[x] and u[0] == x[0] for u in X)), len(X)) for x in X)
    proxy = sum(F(bits(len(groups[i][y])), len(G)) for y in G)
    info.append(bits(len(G))-h)
    lattice.append(bits(len(G))-proxy)
    assert h == 0 and proxy == 1-i
    print('SSE/s', cost, 'density', density, 'gamma', abs(density-target),
          'H and proxy in log 2 units', h, proxy, 'MI', info[i])

# Splitting by Z costs 4s, so the s copies of each point need a center within distance 2.
radius = sum(sse(features[0], {x for x in X if x[1] == z}) for z in G)**0.5
assert radius == 2 and 2*radius < 2*scale
print('radius bound', radius)
gain = info[1]-info[0]
delta = lattice[1]-lattice[0]
assert gain == 0 and delta == 1 and gain < delta
print('gain and limiting RHS in log 2 units', gain, delta)
floor = log1p(exp(-1))  # outer positive-label BCE at inner sigmoid supremum
assert floor > 0
print('double sigmoid positive-label BCE floor', floor)

for s in (2, 100, 10000):
    N = len(X)*s
    L = 2*log(s)
    gate = F(s*s, 1+s*s)
    eps = F(9, s)
    assert gate >= F(1, 2)
    for x in X:
        y = x[0]
        # Logits in units of L. The second classifier copies indicator logits.
        q = [{0: 1}, {0: 1, **{c: c*features[1][x][0] for c in G}}]
        refined = [{c: q[0][0] for c in G}, {c: gate*q[1][c] for c in G}]
        total = 0
        bound = 0
        for i in range(2):
            assert q[i].keys() == attributes[i]
            for logits, positives in ((q[i], incidence[y]), (refined[i], groups[i][y])):
                margins = [v if c in positives else -v for c, v in logits.items()]
                assert min(margins) >= F(1, 2)
                loss = sum(log1p(s**(-2*float(m))) for m in margins)
                assert loss <= eps
                total += loss
                bound += F(len(margins), s)
        gap = refined[1][y]-refined[1][-y]
        assert gap >= 1
        total += log1p(s**(-2*float(gap)))
        bound += F(1, s)
        assert total <= bound == eps
    print('N', N, 'L', L, 'loss including final BCE', total, 'epsilon', eps)
print('OK')
