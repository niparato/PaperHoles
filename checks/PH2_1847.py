from itertools import product, combinations
from collections import Counter

V = tuple(range(1, 7))
features = {v: 1 if v <= 3 else 2 for v in V}
A = tuple(map(frozenset, ((1,2,3),(1,4,5),(2,4,6),(3,5,6))))
B = tuple(map(frozenset, ((1,2,4),(1,3,5),(2,3,6),(4,5,6))))

def atomic(edges, tup, contained, merge):
    vertices = set(tup)
    if contained:
        projected = [e for e in edges if e <= vertices]
    else:
        projected = [e & vertices for e in edges if len(e & vertices) >= 2]
    assert len(projected) == len(set(projected))
    if merge:
        projected = set(projected)
    return (tuple(tup[i] == tup[j] for i in range(len(tup)) for j in range(i)),
            tuple(features[v] for v in tup),
            tuple(sorted(tuple(i for i, v in enumerate(tup) if v in e) for e in projected)))

def folklore_edges():
    result = set()
    for s in product(V, repeat=2):
        for w in V:
            result.add(frozenset((s, (w,s[1]), (s[0],w))))
    return result

for edges in (A, B):
    assert len(set(edges)) == 4 and all(len(e) == 3 and e <= set(V) for e in edges)
    assert all(sum(v in e for e in edges) == 2 for v in V)
pairs = list(combinations(V, 2))
counts = [tuple(sum(set(p) <= e for e in edges) for p in pairs) for edges in (A,B)]
assert counts[0] == counts[1]
assert sum(counts[0]) == 12 and counts[0].count(0) == 3
assert max(counts[0]) == 1
fe = folklore_edges()
assert len(fe) == 216
# Uniform edge colors and identical initial tuple colors, on the same incidence
# structure, make every subsequent deterministic refinement identical.
for contained, merge in product((False, True), repeat=2):
    assert all(atomic(A, s, contained, merge) == atomic(B, s, contained, merge)
               for s in product(V, repeat=2))
    witness = atomic(A, (1,2,3), contained, merge)
    initial3 = [Counter(atomic(edges, s, contained, merge) for s in product(V, repeat=3))
                for edges in (A,B)]
    a, b = (h[witness] for h in initial3)
    assert (a,b) == (6,0)
    # The proof's claimed matching of ISO_3(u,w) for every w, with g=id.
    u = (1,2)
    possible = [w for w in V if atomic(B, u+(w,), contained, merge) == witness]
    assert not possible
print(''.join(''.join(map(str, sorted(e))) for e in A), ''.join(''.join(map(str, sorted(e))) for e in B))
print(''.join(map(str, sorted(A[0]))))
print('vertices: 6; edges: 4; degree: 2; edge size: 3')
print('unordered pairs: 15; covered: 12; uncovered: 3')
print('ordered pairs: 36; folklore tuple hyperedges: 216')
print('ordered triples: 216; witness multiplicities: 6 versus 0')
print('proof matching candidates: 0')
print('OK')
