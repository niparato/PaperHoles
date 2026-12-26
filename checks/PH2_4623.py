from itertools import combinations

V = 'XYAB'  # topological order
D1 = {'XA', 'AB', 'YB'}
D2 = D1 | {'XB'}
empty = frozenset()
Z = frozenset('AB')
family = {empty, Z}
pairs = list(combinations(V, 2))


def subsets(s):
    for k in range(len(s) + 1):
        yield from map(frozenset, combinations(s, k))


def paths(d, x, y, prefix=''):
    if x == y:
        yield prefix + x
        return
    for v in V:
        if v not in prefix and (x+v in d or v+x in d):
            yield from paths(d, v, y, prefix+x)


def ancestor(d, x, y):
    return x == y or any(a == x and ancestor(d, b, y) for a, b in d)


def interiors_open(d, p, z):
    for a, b, c in zip(p, p[1:], p[2:]):
        if a+b in d and c+b in d:
            if not any(ancestor(d, b, v) for v in z):
                return False
        elif b in z:
            return False
    return True


def tests(d, sets):
    return {(x, y, z): {p for p in paths(d, x, y) if interiors_open(d, p, z)}
            for z in sets for x, y in pairs if x not in z and y not in z}


def closure(d, table):
    edges = set()
    for x, y in pairs:
        if all(active for (a, b, z), active in table.items() if (a, b) == (x, y)):
            if ancestor(d, x, y):
                edges.add(x+y)
            elif ancestor(d, y, x):
                edges.add(y+x)
            else:
                edges.add(x+'<->'+y)
    return edges


def det(m):
    if not m:
        return 1
    return sum((-1)**i * a * det([r[:i]+r[i+1:] for r in m[1:]])
               for i, a in enumerate(m[0]))


def check_gaussian(d):
    # Each row gives the coefficients of the independent standard normal noises.
    rows = {}
    for v in V:
        rows[v] = [int(v == u) + sum((3 if a+b == 'XB' else 1)*rows[a][i]
                                    for a, b in d if b == v)
                   for i, u in enumerate(V)]
    cov = {(a, b): sum(x*y for x, y in zip(rows[a], rows[b])) for a in V for b in V}
    assert det([[cov[a, b] for b in V] for a in V]) == 1
    full = tests(d, subsets(V))
    for (x, y, z), active in full.items():
        s = sorted(z)
        minor = det([[cov[a, b] for b in [y]+s] for a in [x]+s])
        assert bool(minor) == bool(active), (x, y, z, minor, active)
    print(len(full), 'Gaussian CI tests agree with d-separation')


print('Definitions 2.1, 3.1-3.4; Lemma 3.5 pp. 4, 17; Lemma C.2 p. 16; Theorem 3.6 pp. 5, 19')
assert empty in family and family < set(subsets(V)) and not set(subsets(Z)) <= family
for d in (D1, D2):
    assert all(V.index(a) < V.index(b) for a, b in d)
    check_gaussian(d)
    t = tests(d, family)
    assert len(t) == sum(len(list(combinations(set(V)-z, 2))) for z in family) == 7
    assert {z for x, y, z in t if x+y == 'XB'} == {empty}
    assert not t['X', 'Y', empty] and not t['Y', 'A', empty]
    assert closure(d, t) == D2
    print(sorted(d), 'closure:', sorted(closure(d, t)))

left, right = tests(D1, family), tests(D2, family)
assert left['X', 'B', empty] == {'XAB'}
assert list(paths(D1, 'X', 'Y')) == ['XABY']
assert right['X', 'Y', Z] == {'XBY'}
diff = {k for k in left if bool(left[k]) != bool(right[k])}
assert diff == {('X', 'Y', Z)}
assert tests(closure(D1, left), subsets(V)) == tests(closure(D2, right), subsets(V))
print('Disagreements:', len(diff), diff)
# Check internal vertices only, not a d-separation query with B in Z.
candidates = list(paths(D1, 'X', 'B'))
assert candidates == ['XAB'] and not any(interiors_open(D1, p, Z) for p in candidates)
assert not interiors_open(D1, 'XABY', Z)
expanded = family | set(subsets(Z))
assert closure(D1, tests(D1, expanded)) == D1
assert not tests(D1, expanded)['X', 'B', frozenset('A')]
print('OK')
