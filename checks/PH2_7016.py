from functools import lru_cache

V = set('abcdxyz')
edges = [('a','x'), ('b','x'), ('c','y'), ('d','y'), ('x','z'), ('y','z')]
arcs = tuple(edges)

def reachable(s, vertices, directed):
    seen = {s}
    while True:
        nxt = seen | {v for u, v in directed if u in seen and v in vertices}
        if nxt == seen:
            return seen
        seen = nxt

def components(vertices):
    left = set(vertices)
    out = []
    while left:
        group = {next(iter(left))}
        while True:
            nxt = group | {v for u,v in edges if u in group and v in left} | {u for u,v in edges if v in group and u in left}
            if nxt == group:
                break
            group = nxt
        out.append(frozenset(group))
        left -= group
    return out

def depth(directed):
    @lru_cache(None)
    def rec(vertices):
        if not vertices:
            return 0
        comps = components(vertices)
        if len(comps) > 1:
            return max(rec(c) for c in comps)
        sources = vertices - {v for u,v in directed if u in vertices and v in vertices}
        assert sources
        return 1 + min(rec(frozenset(vertices - reachable(s, vertices, directed))) for s in sources)
    return rec

assert len(V) == 7 and len(edges) == 6 and len(set(map(frozenset, edges))) == 6
assert all(u != v and u in V and v in V for u,v in edges)
assert len(components(V)) == 1  # connected with |E|=|V|-1, hence a tree
assert {v for v in V if not any(w == v for _,w in arcs)} == set('abcd')
R = {s: reachable(s, V, arcs) - {s} for s in 'abcd'}
assert R == {'a': set('xz'), 'b': set('xz'), 'c': set('yz'), 'd': set('yz')}
d = depth(arcs)
assert d(frozenset(V)) == 3
for s in 'abcd':
    rem = V - reachable(s, V, arcs)
    assert sorted(d(c) for c in components(rem)) == [1, 2]
assert (R['c'] & R['d']) - R['a'] == {'y'}
assert (R['a'] & R['d']) - R['c'] == set()
assert sum('x' in e for e in edges) == 3
# Every orientation of a tree is acyclic. Check the exact maximum as well.
depths = []
for mask in range(1 << len(edges)):
    oriented = tuple((v,u) if mask >> i & 1 else (u,v) for i,(u,v) in enumerate(edges))
    depths.append(depth(oriented)(frozenset(V)))
assert max(depths) == 3
print('Theorem 28, p. 13: intersection is empty; y is the other witness')
print('depth', d(frozenset(V)), 'maximum', max(depths), 'sources', ''.join(sorted(R)))
print('OK')
