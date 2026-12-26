from collections import Counter

G = [(0,6),(0,7),(0,12),(1,6),(1,8),(1,9),(2,4),(2,9),(2,10),(3,5),(3,10),
     (3,12),(4,5),(4,13),(5,11),(6,10),(7,12),(7,13),(8,9),(8,11),(11,13)]
H = [(0,2),(0,8),(0,9),(1,2),(1,3),(1,7),(2,3),(3,4),(4,9),(4,10),(5,7),
     (5,11),(5,12),(6,8),(6,9),(6,11),(7,10),(8,13),(10,13),(11,12),(12,13)]
K = L = 2
assert 0 < L <= K
V = range(14)


def check(edges):
    assert len(edges) == len(set(edges)) == 21
    one = [set() for v in V]
    for u, v in edges:
        assert u in V and v in V and u < v
        one[u].add(v)
        one[v].add(u)
    assert all(len(s) == 3 for s in one)
    seen = {0}
    for _ in V:
        seen |= set().union(*(one[u] for u in seen))
    assert seen == set(V)
    two = [set().union(*(one[u] for u in one[v])) - one[v] - {v} for v in V]
    print(len(seen), 'vertices,', len(edges), 'edges:', edges)

    def bag(colors, neighbors):
        return tuple(sorted(colors[u] for u in neighbors))

    initial = [0 for v in V]
    first = [(initial[v], bag(initial, one[v]), bag(initial, two[v])) for v in V]
    a = [len(c[2]) for c in first]
    assert Counter(a) == {4:6, 5:4, 6:4}
    assert all(len(c[1]) < len(c[2]) for c in first)
    print('first:', Counter(a))
    full = [(a[v], bag(a, one[v]), bag(a, two[v])) for v in V]
    pruned = [(x, z) for x, y, z in full]
    counts = Counter(pruned)
    assert len(counts) == 7
    for (x, z), n in sorted(counts.items()):
        print(x, ''.join(map(str, z)), n)
    target = (5, (4,4,4,5,6))
    mixed = [sum(a[u] for u in one[v]) for v in V]
    values = [mixed[v] for v in V if pruned[v] == target]
    print('matched vertices and mixed sums:', [(v, mixed[v]) for v in V if pruned[v] == target])
    witness = (target[0], (4,5,5), target[1])
    print(witness, ''.join(map(str, witness[1])), full.count(witness))
    third = [(pruned[v], bag(pruned, two[v])) for v in V]
    return counts, full.count(witness), sorted(values), Counter(third)


print('Theorem 4.5 (p. 5), eqs. (30)-(32) (p. 17), proof p. 31')
p, n, m, t = check(G)
q, r, s, u = check(H)
assert p == q and (n, r) == (2, 0)
assert m == [14, 14] and s == [16, 16]
assert t != u


def truncate(cut):
    """Cube graph with each vertex x in cut replaced by a triangle with corners (x, 0), (x, 1), (x, 2)."""
    def end(x, i):
        return (x, i) if x in cut else (x,)
    one = {}
    for x in (format(k, '03b') for k in range(8)):
        for i in range(3):
            y = x[:i] + '10'[int(x[i])] + x[i+1:]
            one.setdefault(end(x, i), set()).add(end(y, i))
            if x in cut:
                one[x, i] |= {(x, j) for j in range(3) if j != i}
    seen = {(cut[0], 0)}
    for _ in one:
        seen |= set().union(*(one[u] for u in seen))
    assert seen == set(one) and all(len(near) == 3 for near in one.values())
    assert all(len(one[u] & one[v]) < 2 for u in one for v in one if u != v)  # no 4-cycle
    two = {v: set().union(*(one[u] for u in one[v])) - one[v] - {v} for v in one}
    kinds = Counter()
    for v in one:
        corners = sum(len(u) == 2 for u in two[v])
        kinds['corner' if len(v) == 2 else 'other', corners, len(two[v]) - corners] += 1
    between = sum(len(u) == 1 for v in one if len(v) == 1 for u in one[v]) // 2
    print(' '.join(cut), 'replaced:', len(one), 'vertices, 3-regular, connected, no 4-cycle')
    for (kind, x, y), number in sorted(kinds.items()):
        print('  ', number, kind + 's, each with', x, 'corners and', y, 'others at distance two')
    print('   edges between two non-corners:', between)
    return one, two, kinds, between


ids = {}


def colors(one, two, rounds, pruned):
    c = {v: 0 for v in one}
    for t in range(rounds):
        used = [two] if pruned and t else [one, two]
        c = {v: ids.setdefault((c[v], *(tuple(sorted(c[u] for u in near[v])) for near in used)), len(ids) + 1)
             for v in one}
    return Counter(c.values())


# Extra rounds: corners and others form the same equitable split for distance two in both graphs, so the
# pruned colors agree for every number of rounds; 2 * 16 rounds are run as well.
one, two, kinds, between = truncate(['000', '001', '110', '111'])
one2, two2, kinds2, between2 = truncate(['000', '011', '101', '110'])
assert kinds == kinds2 == {('corner', 2, 2): 12, ('other', 6, 0): 4}
assert between > 0 == between2
for rounds in range(1, 33):
    assert colors(one, two, rounds, True) == colors(one2, two2, rounds, True)
    assert len(colors(one, two, rounds, True)) == 2
    assert (colors(one, two, rounds, False) == colors(one2, two2, rounds, False)) == (rounds == 1)
print('pruned color counts agree in rounds 1 to 32, ordinary ones only in round 1')
print('OK')
