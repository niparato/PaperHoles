from collections import Counter
from fractions import Fraction
from math import comb, tanh

V = range(6)
times = (0, 1)
cycle = {tuple(sorted((v, (v + 1) % len(V)))) for v in V}
D = {'A': (cycle, {(0, 1)}), 'B': (cycle, {(0, 2)})}
assert len(cycle) == len(V) and all(a < b for a, b in zip(times, times[1:]))
nodes = [(g, t, v) for g in D for t in times for v in V]
width = 16
labels = dict.fromkeys(nodes, (1,) * width)
assert len(set(labels.values())) == 1 and all(any(z) for z in labels.values())
incoming = {x: [] for x in nodes}
outgoing = {x: [] for x in nodes}
for g, snapshots in D.items():
    assert len(snapshots) == len(times)
    for i, edges in enumerate(snapshots):
        for a, b in edges:
            assert a in V and b in V and a < b
            for u, v in ((a, b), (b, a)):
                for j in range(i, len(times)):
                    x, y = (g, times[i], u), (g, times[j], v)
                    assert times[j] - times[i] == j - i
                    outgoing[x].append((j - i, y))
                    incoming[y].append((j - i, x))


def refine(old, directions):
    # Full tuples implement a common injective hash. For incoming only,
    # equality forces equal network outputs, even for noninjective maps.
    return {x: (old[x], *(tuple(sorted((r, old[y]) for r, y in adj[x]))
                          for adj in directions)) for x in nodes}


def hist(state, g):
    return Counter(state[x] for x in nodes if x[0] == g)


both = (incoming, outgoing)
first = refine(labels, both)
W, U, Q = (first['A', t, v] for t, v in [(0, 0), (1, 0), (1, 2)])
assert len({W, U, Q}) == 3
second = refine(first, both)
for g in D:
    assert hist(first, g) == Counter({W: 6, U: 2, Q: 4})
    counts = []
    for v in V:
        x = g, 0, v
        assert first[x] == W
        assert (first[g, 1, v] == U) == any(v in e for e in D[g][1])
        counts.append(sum(r == 1 and first[y] == U for r, y in outgoing[x]))
    print(g, tuple(counts))
    assert counts == {'A': [1, 1, 1, 0, 0, 1], 'B': [0, 2, 0, 1, 0, 1]}[g]
witness = second['B', 0, 1]
assert [hist(second, g)[witness] for g in D] == [0, 1]
assert hist(second, 'A') != hist(second, 'B')

# Check closure of the three classes under received messages.
patterns = {W: [(0, W)] * 2, U: [(0, U)] + [(1, W)] * 2, Q: [(1, W)] * 2}
for x in nodes:
    assert Counter((r, first[y]) for r, y in incoming[x]) == Counter(patterns[first[x]])
L = 2
state = labels
for _ in range(L):
    state = refine(state, (incoming,))
    assert hist(state, 'A') == hist(state, 'B')
    assert sorted(hist(state, 'A').values()) == [2, 4, 6]
x, y = ('B', 0, 0), ('B', 0, 1)
assert second[x] != second[y] and state[x] == state[y]

rho = Fraction(1, 2)
c, d = -1, 1
assert 0 < rho < 1 and c < d and tanh(0) == 0
for g in D:
    # Messages by (sender time, receiver time).
    parts = Counter((y[1], x[1]) for x in nodes if x[0] == g for _, y in incoming[x])
    assert parts == {(0, 0): 12, (0, 1): 12, (1, 1): 2}
    print(g, 'messages', *parts.values())
sizes = sum(map(len, incoming.values())), len(nodes)
assert sizes == (52, 24)
# Distinct vectors differ in at least one coordinate. Use occurrence
# counts instead of distinct input counts in the p. 15 product.
a, b = (1 - comb(n, 2) * rho**width for n in sizes)
assert min(a, b) > 0
bound = (a * b)**L
assert bound > Fraction(1, 2)
# An equal symbolic multiset precludes separation for every draw.
possible = hist(state, 'A') != hist(state, 'B')
assert not possible
print('Theorem B.1 (p. 14), (9)-(10); p. 15 product; D.2 (p. 17)')
print('width', width, 'occurrences', *sizes, 'product', bound, 'probability', int(possible))
print('OK')
