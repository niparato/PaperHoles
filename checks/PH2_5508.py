from itertools import product

letters = {0, 1}
# Each transition table is a set of edges; limit sources are exact sets.
A = ({'s', 'f'}, {'s'}, {'f'},
     {('s', a, q) for a in letters for q in ('s', 'f')},
     {(frozenset('s'), q) for q in ('s', 'f')}, set())
Q, I, F, succ, left, right = B = tuple(set() for _ in range(6))
for c in letters:
    u, m, f = [(c, x) for x in 'UMF']
    Q.update([u, m, f])
    I.update([u, m])
    F.add(f)
    succ.update(product([u], letters, [u, m]))
    succ.update(product([m], [c], [u, m, f]))
    left.update(product([frozenset([u])], [u, m]))
    left.update(product([frozenset([m]), frozenset([u, m])], [m, f]))

assert A[0].isdisjoint(Q)
D = tuple(x | y for x, y in zip(A, B))
for states, start, final, edges, limits, reverse in (A, B, D):
    assert start <= states and final <= states and not start & final
    assert all({p, q} <= states and a in letters for p, a, q in edges)
    assert all(P <= states and q in states for P, q in limits)
    assert not reverse

# A's constant interior run works at every kind of cut.
s, = A[1]
for q in A[1] | A[2]:
    assert all((s, a, q) in A[3] for a in letters)
    assert (frozenset([s]), q) in A[4]

# Exhaustively compare B's local rules with the marked-set conditions.
for c in letters:
    u, m, f = [(c, x) for x in 'UMF']
    assert I & {u, m, f} == {u, m} and F & {u, m, f} == {f}
    for p, a, q in product([u, m, f], letters, Q):
        allowed = (p == u or (p == m and a == c)) and (q in (u, m) or (q == f and p == m))
        assert ((p, a, q) in succ) == allowed
    for P, q in product([{u}, {m}, {u, m}], Q):
        allowed = q == m or (q == u and m not in P) or (q == f and m in P)
        assert ((frozenset(P), q) in left) == allowed
    assert all(P <= {u, m} or P.isdisjoint({u, m, f}) for P, q in left)

# Project paths of the disjoint union to acceptance in each component.
def bits(pairs):
    return tuple(any(p in T[1] and q in T[2] for p, q in pairs) for T in (A, B))

pairs = {(p, p) for p in D[1]}
empty = bits(pairs)
assert empty == (False, False)
# Close under both letters until all reachable endpoint relations are covered.
pending, seen = [pairs], set()
while pending:
    pairs = pending.pop()
    for a in letters:
        nxt = frozenset((p, r) for p, q in pairs for t, b, r in D[3] if t == q and b == a)
        assert bits(nxt) == (True, True)
        if nxt not in seen:
            seen.add(nxt)
            pending.append(nxt)

# Infinite inputs proved in the text: both colors stationary on w;
# nonempty well-ordered constructibles have at least one club color.
def limit_acceptance(clubs):
    # The local rules above identify feasible cofinal marking with a club.
    # Either presence or absence of cofinal U must give the same decision.
    first = any(P == {s} and q in A[2] for P, q in A[4])
    branches = []
    for c in letters:
        marked = {(c, 'M')} if clubs[c] else set()
        decisions = {any(P == tail and q in F for P, q in left)
                     for tail in (marked, marked | {(c, 'U')}) if tail}
        decision, = decisions
        branches.append(decision)
    return first, any(branches)

stationary = (True, True)
w = limit_acceptance([not stationary[1-c] for c in range(2)])
# Successor lengths use the singleton last position, as for one letter.
constructible = {empty} | {bits(pairs) for pairs in seen}
for clubs in product((False, True), repeat=2):
    if any(clubs):
        constructible.add(limit_acceptance(clubs))
assert all(x == y for x, y in constructible)
assert w == (True, False)
possible = {pair for pair in constructible if pair == w}
assert not possible
print('Constructible pairs:', constructible, 'w:', w, 'compatible pairs:', possible)
print('OK')
