from itertools import combinations, product

M = ('e', 'x', 'y')
e, x, y = M


def mul(a, b):
    return b if a == e else a


def left(a):
    return a


def right(a):
    return a


def parallel(a, b):
    return mul(right(a), left(b)) == mul(left(b), right(a))


def interchange(a, b):
    return parallel(a, b) and parallel(b, a)


for a in M:
    assert mul(a, e) == a == mul(e, a)
    assert left(a) == a == right(a)
    assert left(right(a)) == right(left(a))
    assert left(left(a)) == a == right(right(a))
for a, b in product(M, repeat=2):
    assert mul(a, b) in M
    for w in (left, right):
        assert w(mul(a, b)) == mul(w(a), w(b))
    assert interchange(a, b) == (mul(a, b) == mul(b, a))
for a, b, c in product(M, repeat=3):
    assert mul(mul(a, b), c) == mul(a, mul(b, c))

cliques = {frozenset(s) for n in range(2, len(M) + 1)
           for s in combinations(M, n)
           if all(not interchange(a, b) for a, b in combinations(s, 2))}
devices = {s for s in cliques if not any(s < t for t in cliques)}
assert devices == {frozenset((x, y))}
U = {a: {s for s in devices if a in s} for a in M}
assert not U[e] and U[x] == U[y] == devices

# No object generators: every arrow has empty source and target lists.
B = ({'d'}, {'h'})
J0, J1 = (set(),), ({'d'},)


def orthogonal_pairs(signature):
    return {(i, j) for i, j in product(range(len(signature)), repeat=2)
            if signature[i].isdisjoint(signature[j])}


def maps(signature, arrows, allowed):
    relations = orthogonal_pairs(signature)
    return {p for p in product(arrows, repeat=len(signature))
            if all(allowed(p[i], p[j]) for i, j in relations)}


def disjoint(a, b):
    return U[a].isdisjoint(U[b])


assert orthogonal_pairs(B) == {(0, 1), (1, 0)}
assert orthogonal_pairs(J0) == {(0, 0)} and not orthogonal_pairs(J1)
# Definition 23: test the defining relations on generator images.
functors = maps(B, M, interchange)
signatures = maps(B, U, disjoint)
all_pairs = set(product(M, repeat=2))
assert all_pairs - functors == {(x, y), (y, x)}
assert functors - signatures == {(x, x), (y, y)}
assert signatures == {p for p in all_pairs if e in p}
assert len(functors) == 7 != len(signatures) == 5
# Proposition 36: the source is commutative, hence has no devices.
assert (x, x) in functors and interchange(x, x) and not disjoint(x, x)
assert all(interchange(e, a) for a in M)  # pure inclusion
print('Theorem 41, Corollary 42, Proposition 36 (p. 12)')
print('Definitions 10, 11, 17, 18, 19, 23, 33, 34')
print('products xy, yx:', mul(x, y), mul(y, x), 'devices:', U)
print(len(all_pairs), len(functors), sorted(functors), len(signatures), sorted(signatures))

empty = len(maps(J0, M, interchange))
total = len(maps(J1, M, interchange))
assert empty == total == len(M)
R = {i: set() for i in range(total)}
forced = maps(B, R, lambda i, j: R[i].isdisjoint(R[j]))
assert len(forced) == 9 != len(functors)
print('device-free, total, forced pairs:', empty, total, len(forced))

# Interchange recorded as a symmetric relation instead of device sets.
# A finite image of the free premonoidal category on Y and f: objects I (empty list) and Y with YY = Y,
# arrows I -> I are 1 and f with ff = f, arrows Y -> Y are words without repeated letters
# in r (f whiskered by Y on the right) and l (f whiskered by Y on the left).
objects = ('I', 'Y')
arrows = [('I', ''), ('I', 'f')] + [('Y', w) for w in ('', 'r', 'l', 'rl', 'lr')]


def then(s, t):
    return s[0], s[1] + ''.join(c for c in t[1] if c not in s[1])


def on_left(a, s):
    return s if a == 'I' else ('Y', s[1].replace('f', 'l').replace('r', ''))


def on_right(s, a):
    return s if a == 'I' else ('Y', s[1].replace('f', 'r').replace('l', ''))


for s in arrows:
    for a, b in product(objects, repeat=2):
        ab = 'Y' if 'Y' in (a, b) else 'I'
        assert on_right(on_left(a, s), b) == on_left(a, on_right(s, b))
        assert on_left(ab, s) == on_left(a, on_left(b, s))
        assert on_right(s, ab) == on_right(on_right(s, a), b)
    for t in (t for t in arrows if t[0] == s[0]):
        assert then(s, t) in arrows
        for a in objects:
            assert on_left(a, then(s, t)) == then(on_left(a, s), on_left(a, t))
            assert on_right(then(s, t), a) == then(on_right(s, a), on_right(t, a))
        for u in (u for u in arrows if u[0] == s[0]):
            assert then(then(s, t), u) == then(s, then(t, u))


def across(s, a):
    # The arrow s: I -> I interchanges with itself with the object a in between.
    p, q = on_right(s, a), on_left(a, s)
    return then(p, q) == then(q, p)


f = ('I', 'f')
assert across(f, 'I') and not across(f, 'Y')
# Signature with an object generator Z and an arrow p from the empty list to itself, related to itself.
# A map (Z -> a, p -> s) preserves the relation if s interchanges with itself. By Definition 23 it extends to a
# functor exactly when s interchanges with itself across the image of every list in Z, that is across I and a.
related = [(a, s) for a in objects for s in arrows if s[0] == 'I' and across(s, 'I')]
extended = [(a, s) for a, s in related if across(s, a)]
assert len(related) == 4 != len(extended) == 3
print('symmetric relation: maps, functors:', len(related), len(extended))
print('OK')
