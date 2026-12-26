from fractions import Fraction as Q

V = set(range(1, 7))
order = (1, 2, 3, 4, 5, 6)
E = {(2, 3), (3, 4), (4, 5), (5, 2), (5, 6), (6, 1), (1, 3)}
assert sorted(order) == sorted(V)
assert all(a in V and b in V and (b, a) not in E for a, b in E)
for start in V:
    reached = {start}
    for _ in V:
        reached |= {b for a, b in E if a in reached}
    assert reached == V

beta = Q(1, 6), Q(2, 6)
assert 0 < beta[0] < beta[1] < 1
sizes = [b * len(V) for b in beta]
assert sizes == [1, 2]
print('Theorem 13 (p. 12), Lemma 10; beta:', *(f'{s}/{len(V)}' for s in sizes))
print('original arcs:', *(f'{a}{b}' for a, b in sorted(E)))


def cycle(vertices):
    return list(zip(vertices, vertices[1:] + vertices[:1]))


def point(vertices, value):
    arcs = cycle(vertices)
    assert set(arcs) <= E
    return {arc: value if arc in arcs else Q(0) for arc in E}


def suffix(x, size):
    assert x.keys() == E and all(0 <= z <= 1 for z in x.values())
    e = x.copy()  # Least possible values, since each fill bound is increasing.
    edges = E.copy()
    for w in order[:size]:
        fills = set()
        for a, b in edges:
            if b != w:
                continue
            for c, d in edges:
                if c == w and a != d:
                    fills.add((a, d))
                    bound = e[a, w] + e[w, d] - 1
                    e[a, d] = max(e.get((a, d), Q(0)), bound)
                    assert e[a, d] >= bound
        edges = {arc for arc in edges if w not in arc} | fills
    expected = {(6, 3), (5, 3)} if size == 2 else {(6, 3)}
    assert e.keys() - E == expected
    assert all((b, a) not in e and 0 <= z <= 1 for (a, b), z in e.items())
    assert all(e[arc] >= x[arc] for arc in E)
    t = len(V) - size
    print('t =', t, 'fills:', *(f'{a}{b}={e[a,b]}' for a, b in sorted(e.keys() - E)))
    return {arc: 1 - t * (1 - e[arc]) for arc in edges}


def feasible(x, size, potentials):
    bounds = suffix(x, size)
    u = dict(zip(order[size:], potentials, strict=True))
    assert all(1 <= z <= len(u) for z in u.values())
    print('u:', *potentials)
    for (a, b), bound in sorted(bounds.items()):
        print(f'{a}{b}:', u[b] - u[a], '>=', bound)
        assert u[b] - u[a] >= bound


def impossible(x, size, vertices, expected):
    bounds = suffix(x, size)
    terms = [bounds[arc] for arc in cycle(vertices)]
    print('cycle', vertices, 'increments:', *terms, 'sum:', sum(terms))
    assert sum(terms) == expected > 0  # Differences around the cycle sum to zero.


C = (2, 3, 4, 5)
A = point(C, Q(129, 160))
B = point((3, 4, 5, 6, 1), Q(41, 50))
print('A:', max(A.values()))
feasible(A, 2, (1, Q(5, 4), Q(3, 2), 1))
impossible(A, 1, C, Q(1, 8))
print('B:', max(B.values()))
feasible(B, 1, (1, 1, Q(11, 10), Q(6, 5), Q(13, 10)))
impossible(B, 2, (3, 4, 5, 6), Q(2, 5))

weight = sum(A[arc] for arc in cycle(C))
limits = []
for size in map(int, sizes):
    r = len(set(C) - set(order[:size]))
    t = len(V) - size
    limits.append(len(C) - Q(r, t))
    print('r/t:', Q(r, t), 'limit:', limits[-1], 'weight:', weight)
assert limits[0] < weight < limits[1]
print('OK')
