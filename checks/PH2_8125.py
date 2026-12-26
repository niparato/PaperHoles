from itertools import product

U, V = set('abc'), set('ku')
m = {'a': 'k', 'b': 'k', 'c': 'u'}
swap = {'a': 'b', 'b': 'a', 'c': 'c'}
# Head, positive body, negative body.
P = {(frozenset(h), frozenset(), frozenset()) for h in ('ac', 'bc')}
F, G = frozenset('a'), frozenset('ab')


def image(atoms):
    return frozenset(m[x] for x in atoms)


assert U.isdisjoint(V) and len(V) < len(U)
assert set(m) == U and image(U) == V
cluster = {x for x in U if sum(m[y] == m[x] for y in U) > 1}
assert cluster == {'a', 'b'} and image(cluster) == {'k'}
assert set(swap) == set(swap.values()) == U and all(swap[x] != x for x in cluster)
assert {tuple(frozenset(swap[x] for x in part) for part in rule) for rule in P} == P
assert set().union(*(part for rule in P for part in rule)) == U
for head, pos, neg in P:
    assert not neg and not pos and head
    assert not cluster & neg and not cluster <= (pos | neg)
    assert head & cluster and head - cluster
assert F and G and F <= cluster and G <= cluster
assert image(F) == image(G) == {'k'}

# The reduct is unchanged. Each empty-body rule requires a head atom.
interpretations = [frozenset(x for x, bit in zip(sorted(U), bits) if bit)
                   for bits in product((0, 1), repeat=len(U))]


def models(facts):
    return {s for s in interpretations if facts <= s and all(s & h for h, _, _ in P)}


def minimal(family):
    return {s for s in family if not any(t < s for t in family)}


A, B = minimal(models(F)), minimal(models(G))
assert A == {frozenset('ab'), frozenset('ac')} and B == {frozenset('ab')}
left, right = set(map(image, A)), set(map(image, B))
assert left == {frozenset('k'), frozenset('ku')} and right == {frozenset('k')}
assert len(left - right) == 1 and image(F) == image(G) and left != right
Y = frozenset('ac')
assert Y in A
candidates = {s for s in models(G) if image(s) == image(Y)}
assert candidates == {frozenset('abc')} and next(iter(B)) < next(iter(candidates))
assert not candidates & B
print('Theorem 35, equation (2):', image(F), image(G), left, right)
print('Proposition 34, Definition 30:', Y, candidates, candidates & B)

# The repaired statement. The answer sets of a positive program are its minimal models.
def rules(*pairs):
    return {(frozenset(h), frozenset(p), frozenset()) for h, p in pairs}


def rename(f, program):
    return {tuple(frozenset(f[x] for x in part) for part in rule) for rule in program}


def answer_sets(program, facts, atoms):
    subsets = [frozenset(x for x, bit in zip(sorted(atoms), bits) if bit)
               for bits in product((0, 1), repeat=len(atoms))]
    return minimal({s for s in subsets if facts <= s and all(s & h or not p <= s for h, p, _ in program)})


# Definition 22 is also met by (a b)(c d), which moves other atoms. For the rules c <- a and d <- b
# the facts {a} and {b} then have the same image, but the answer sets do not.
H = rules(('c', 'a'), ('d', 'b'))
assert rename(dict(zip('abcd', 'badc')), H) == H
merge = dict(zip('abcd', 'kkcd'))
images = [{frozenset(merge[x] for x in s) for s in answer_sets(H, {x}, 'abcd')} for x in 'ab']
assert images == [{frozenset('kc')}, {frozenset('kd')}]
print('Definition 22, symmetry (a b)(c d):', *images)

# P3 meets both added conditions, and Q = m(P3) satisfies equation (2) for every set of facts.
P3 = rules(('ab', ''), ('c', 'a'), ('c', 'b'))
assert rename(swap, P3) == P3
assert all(not cluster <= pos and (len(head & cluster) != 1 or len(head) == 1) for head, pos, _ in P3)
for facts in interpretations:
    assert set(map(image, answer_sets(P3, facts, U))) == answer_sets(rename(m, P3), image(facts), V)
print('Example 23, Q = m(P3): equation (2) holds for all', len(interpretations), 'sets of facts')
print('OK')
