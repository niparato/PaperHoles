from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product

# A and B denote L_1 and L_2. Each node has its own independent noise.
parents = {'X': {}, 'A': {}, 'B': {}, 'V': {'X': 1, 'A': 1},
           'W': {'A': 1, 'B': 1}, 'Y': {'V': 1, 'B': 2}}
obs = 'XVWY'
var = {x: 3 if x == 'W' else 1 for x in parents}
coef = {}
for x, pa in parents.items():
    assert pa.keys() <= coef.keys() and var[x] > 0
    coef[x] = {u: int(x == u) + sum(b * coef[p][u] for p, b in pa.items())
               for u in parents}
    assert coef[x][x] == 1


@cache
def cov(x, y, z=()):
    if not z:
        return Fraction(sum(coef[x][u] * coef[y][u] * var[u] for u in parents))
    k, rest = z[-1], z[:-1]
    assert cov(k, k, rest) > 0
    return cov(x, y, rest) - cov(x, k, rest) * cov(k, y, rest) / cov(k, k, rest)


def tests(nodes):
    for x, y in combinations(nodes, 2):
        others = [u for u in nodes if u not in (x, y)]
        for n in range(len(others) + 1):
            for z in combinations(others, n):
                yield x, y, z


# g[x,y] is the endpoint mark at x. Only tail-to-head edges are directed.
def reach(g):
    r = {(x, y) for x, y in g if g[x, y] == '-' and g[y, x] == '>'}
    for k in parents:
        r |= {(x, y) for x, a in r for b, y in r if a == k == b}
    return r


def paths(g, nodes, x, y):
    others = [u for u in nodes if u not in (x, y)]
    for n in range(len(others) + 1):
        for mid in permutations(others, n):
            path = (x, *mid, y)
            if all(edge in g for edge in zip(path, path[1:])):
                yield path


def colliders(g, path):
    return {v for u, v, w in zip(path, path[1:], path[2:])
            if g[v, u] == g[v, w] == '>'}


def active(g, r, path, z):
    c = colliders(g, path)
    return (not (set(path[1:-1]) - c).intersection(z)
            and all(v in z or any((v, u) in r for u in z) for v in c))


def separated(g, r, nodes, x, y, z):
    return not any(active(g, r, p, z) for p in paths(g, nodes, x, y))


dag = {}
for y, pa in parents.items():
    for x in pa:
        dag[x, y], dag[y, x] = '-', '>'
r = reach(dag)
assert not any(x == y for x, y in r)
full = list(tests(parents))
for t in full:
    assert (cov(*t) == 0) == separated(dag, r, parents, *t), t
assert len(full) == 240
print('DAG checks:', len(full))
queries = list(tests(obs))
ci = {t for t in queries if cov(*t) == 0}
assert ci == {('X', 'W', ()), ('X', 'Y', ('V',))}
print('Observed independences:', ci)
# Matching all separations ensures maximality on this skeleton.
edges = [e for e in combinations(obs, 2) if e not in {t[:2] for t in ci}]
assert edges == [('X', 'V'), ('V', 'W'), ('V', 'Y'), ('W', 'Y')]
mags = []
count = 0
for marks in product(('->', '>-', '>>'), repeat=len(edges)):
    count += 1
    g = {}
    for (x, y), pair in zip(edges, marks):
        g[x, y], g[y, x] = pair
    r = reach(g)
    if any(x == y or g.get((x, y)) == '>' for x, y in r):
        continue
    if all(separated(g, r, obs, *t) == (t in ci) for t in queries):
        mags.append(g)
assert count == 81 and len(mags) == 2
print('Orientations:', count, 'matching MAGs:', len(mags))
pag = {e: a if a == mags[1][e] else 'o' for e, a in mags[0].items()}
assert [pag[x, y] + pag[y, x] for x, y in edges] == ['o>', '>>', '->', '>>']
assert {g['X', 'V'] for g in mags} == {'-', '>'}
assert {('X', 'Y') in reach(g) for g in mags} == {False, True}
explicit = ('X', 'Y') in reach(pag)
nonanc = {v for v in obs[1:] if all(('X', v) not in reach(g) for g in mags)}
pa, ne = set(), set()
for y in obs[1:]:
    for p in paths(pag, obs, 'X', y):
        if colliders(pag, p) != set(p[1:-1]):
            continue
        if pag[p[:2]] == '>' and set(p[1:]) <= nonanc:
            pa.add(y)
        if pag[p[:2]] == 'o' and set(p[2:]) <= nonanc:
            ne.add(y)
assert not pa and ne == {'V', 'W'}
z = tuple(sorted(pa | ne))
for g in mags:
    assert colliders(g, obs) == set(z)
    assert not active(g, reach(g), obs, ('V',))
    assert active(g, reach(g), obs, z)
    assert not active(g, reach(g), 'XVY', z)
print('Appendix C.2 (p. 19): active through', z)
block = [[cov(x, y) for y in z] for x in z]
assert block == [[3, 1], [1, 5]]
assert [cov('X', v) for v in z] == [1, 0]
assert [cov(v, 'Y') for v in z] == [3, 3] and cov('X', 'Y') == 1
partial = cov('X', 'Y', z)
assert partial == Fraction(1, 7)
assert not explicit and (partial != 0) != explicit
print('Explicit:', explicit, 'conditional covariance:', partial)
# Corrected set: collider paths from X that meet no explicit descendant of X.
r = reach(pag)
s = {y for y in obs[1:] for p in paths(pag, obs, 'X', y)
     if colliders(pag, p) == set(p[1:-1]) and not any(('X', v) in r for v in p[1:])}
assert s == {'V', 'W', 'Y'}
print('Corrected set S:', sorted(s), '(existence of the path in the proof: Zhang, 2006)')
# Definition 8: V is the only circle neighbor of X, so the only maximal clique gives Ne*.
assert [v for v in obs[1:] if pag.get(('X', v)) == 'o'] == ['V']
print('Set of Definition 8:', sorted(ne))
print('OK')
