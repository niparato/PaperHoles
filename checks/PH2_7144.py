from itertools import combinations, product
from math import comb


def check(n):
    assert n >= 5
    V = set(range(1, n + 1))
    A = {1, 2}
    B = V - A
    edges = {frozenset(e) for e in product(A, B)}
    assert len(edges) == 2 * (n - 2) and all(len(e) == 2 for e in edges)
    N = {v: {w for w in V if {v, w} in edges} for v in V}
    assert all(N[v] == (B if v in A else A) for v in V)
    assert max(map(len, N.values())) == n - 2
    assert min(map(len, N.values())) == 2

    plexes = set()
    d = 0
    for size in range(n + 1):
        for vertices in combinations(V, size):
            S = frozenset(vertices)
            degrees = {v: len(N[v] & S) for v in S}
            if S:
                d = max(d, min(degrees.values()))
                assert not any(degrees.values()) or any(degrees[v] <= 2 for v in S & B)
            a, b = len(S & A), len(S & B)
            valid = all(t >= size - 2 for t in degrees.values())
            assert valid == (a <= 2 and b <= 2)
            if valid:
                plexes.add(S)
    assert d == 2
    maximal = {S for S in plexes if not any(S < T for T in plexes)}
    for S in plexes:
        if S <= A or S <= B:
            assert any(S | {v} in plexes for v in (B if S <= A else A))
    assert maximal == {frozenset(A.union(pair)) for pair in combinations(B, 2)}
    for S in maximal:
        assert len(S) == 4
        distances = [1 if w in N[v] else 2 if N[v] & N[w] & S else float('inf')
                     for v, w in combinations(S, 2)]
        assert max(distances) == 2

    # The biclique already spans V and contains every edge.
    assert A | B == V and all({v, w} in edges for v in A for w in B)
    partners = {v: B - N[v] - {v} for v in B}
    assert all(len(P) == n - 3 for P in partners.values())
    pairs = {frozenset((v, w)) for v in B for w in partners[v]}
    count = len(maximal)
    assert count == len(pairs) == comb(n - 2, 2)
    assert 2 * count == (n - 2) * (n - 3)
    if n >= 9:
        assert count > n * d
    print(f'n={n}, d={d}, outputs={count}, nd={n*d}')
    return count


print('Definition 2 (p. 5), Lemma 20 (p. 13), Theorem 23 (p. 14)')
counts = [check(n) for n in range(5, 12)]
# A linear count has zero second differences; the formula above has unit ones.
assert all(z - 2*y + x == 1 for x, y, z in zip(counts, counts[1:], counts[2:]))
print('OK')
