from fractions import Fraction as F
from itertools import combinations, permutations
from math import floor, prod

points = {name: tuple(F(v, 100) for v in coords) for name, coords in
          zip('xyz', [(10, 51), (20, 71), (30, 61)])}
eps, k = F(1, 2), 2
shifts = [F(v, 100) for v in (85, 75, 34)]
width = 2 * eps
d, t = len(points['x']), len(shifts)
assert eps > 0 and width == 1 and k > 0 and t == 3 and d == 2
assert all(len(p) == d for p in points.values())
coords = [v for p in points.values() for v in p]
assert 0 < min(coords) <= max(coords) < 1


def decimal(v):
    n = v * 100
    assert n.denominator == 1
    return f'{int(n)//100}.{int(n)%100:02}'


print('d, eps, k, t:', d, eps, k, t)
for p, values in points.items():
    print(p, *map(decimal, values))
hashes = []
lengths = []
for s, pair in zip(shifts, ['yz', 'xy', 'xz']):
    h = {p: tuple(floor((v+s)/width) for v in values) for p, values in points.items()}
    hashes.append(h)
    assert [a+b for a, b in combinations(points, 2) if h[a] == h[b]] == [pair]
    # Intersect the shift intervals for every coordinate floor.
    bounds = [j*width-v for p in points for j, v in zip(h[p], points[p])]
    lo, hi = max(0, max(bounds)), min(width, min(bounds)+width)
    assert 0 <= lo < s < hi <= width
    lengths.append((hi-lo)/width)
    print(decimal(s), h, pair, decimal(lo), decimal(hi))
prob = prod(lengths)
assert prob == F(1, 1000)
print('shift probability:', prob)


def bucket(h, p, active):
    return {q for q in active if h[q] == h[p]}


def core(active):
    return {p for p in active if any(len(bucket(h, p, active)) >= k for h in hashes)}


def graph(C):
    return {p+q for p, q in combinations(sorted(C), 2) if any(h[p] == h[q] for h in hashes)}


def component(p, edges):
    seen = {p}
    while True:
        more = {q for e in edges if seen.intersection(e) for q in e} - seen
        if not more:
            return seen
        seen.update(more)


for order in permutations('xy'):
    active, C, edges = set(), set(), set()
    for p in points:
        active.add(p)
        new = set()
        for h in hashes:
            b = bucket(h, p, active)
            if len(b) > k:
                new.add(p)
            elif len(b) == k:
                new.update(b-C)
        C.update(new)
        assert C == core(active)
        assert new == {'x': set(), 'y': set('xy'), 'z': {'z'}}[p]
        if not new:
            assert not C  # No core neighbor for LinkNonCorePoint.
        for c in (order if p == 'y' else sorted(new)):
            edges = {e for e in edges if c not in e}
            for h in hashes:
                others = bucket(h, c, active) - {c}
                assert len(others) <= 1  # No predecessor-successor edge to cut.
                for q in others:
                    edge = ''.join(sorted((c, q)))
                    if q not in component(c, edges):
                        edges.add(edge)
                    else:
                        assert edge == 'xz' and edges == {'xy', 'yz'}
                        print('rejected', edge)
        print('add', p, C, graph(C), edges)
        assert edges == {'x': set(), 'y': {'xy'}, 'z': {'xy', 'yz'}}[p]
    assert graph(C) == {'xy', 'yz', 'xz'} and component('x', edges) == C
    assert 'y' in C
    changed = set()
    for i, h in enumerate(hashes):
        b = bucket(h, 'y', active)
        assert len(b - {'y'}) <= 1  # Even unlinking y cannot link two neighbors.
        if len(b) == k:
            changed.update(q for q in b if all(len(bucket(g, q, active)) < k
                           for j, g in enumerate(hashes) if j != i))
    print('Algorithm 2 lines 22, 24-26: C prime', changed)
    assert not changed
    active.remove('y')
    C.remove('y')
    edges = {e for e in edges if 'y' not in e}
    assert C == core(active) == set('xz') and graph(C) == {'xz'} and not edges
    counts = [len({frozenset(component(p, E)) for p in C}) for E in (graph(C), edges)]
    print('line 27: H, G[C], component counts', graph(C), edges, counts)
    assert counts == [1, 2] and 'z' not in component('x', edges)
print('OK')
