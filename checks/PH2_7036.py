from itertools import combinations, permutations, product
from functools import reduce
from operator import xor

bits = (0, 1)
blocks = [('A', 'uv'), ('E', 'xy'), ('A', 'w'), ('E', 'z')]
Q = ''.join(group for _, group in blocks)
U = {a for kind, group in blocks if kind == 'A' for a in group}
assert len(set(Q)) == len(Q) and all(a != b for (a, _), (b, _) in zip(blocks, blocks[1:]))


def rows(order):
    return (dict(zip(order, values)) for values in product(bits, repeat=len(order)))


def target(u, v, x, y, w, z):
    return (x ^ y) == (u | v) and z == w


# A literal is (variable, value making it true).
phi = frozenset(frozenset((a, 1-b) for a, b in r.items())
                for r in rows(Q) if not target(**r))
assert len(phi) == 48
assert all(len(c) == len(Q) and set(dict(c)) == set(Q) for c in phi)


def restrict(matrix, r):
    return frozenset(frozenset((a, b) for a, b in c if a not in r)
                     for c in matrix if not any(r.get(a) == b for a, b in c))


def true(order, matrix):
    if not order:
        assert all(not c for c in matrix)
        return not matrix
    a = order[0]
    return (all if a in U else any)(true(order[1:], restrict(matrix, {a: b})) for b in bits)


for r in rows(Q):
    assert true('', restrict(phi, r)) == target(**r)
assert true(Q, phi)
pred = {a: {a} for a in Q}
for chain in ('uxwz', 'vywz'):
    for i, a in enumerate(chain):
        pred[a].update(chain[:i])
level = {a: i for i, (_, group) in enumerate(blocks) for a in group}
for a in Q:
    assert a in pred[a]
    for b in pred[a] - {a}:
        assert level[b] < level[a] and pred[b] <= pred[a]
orders = [''.join(p) for p in permutations(Q) if all(pred[a] <= set(p[:i+1]) for i, a in enumerate(p))]
assert len(orders) == 6 and Q in orders
for order in orders:
    early, late = [a for a in order if a in 'xy']
    assert set('uv') <= set(order[:order.index(late)]) and order.index('w') < order.index('z')
    for r in rows('uvw'):
        assert not restrict(phi, r | {early: 0, late: r['u'] | r['v'], 'z': r['w']})
    assert true(order, phi)
print(len(phi), 'clauses;', len(orders), 'true extensions:', *orders)

edges = {frozenset(pair) for c in phi for pair in combinations(dict(c), 2)}
assert edges == {frozenset(pair) for pair in combinations(Q, 2)}
forget = 'wzuxvy'
bags = [set()]
for a in Q:
    bags.append(bags[-1] | {a})
for a in forget:
    bags.append(bags[-1] - {a})
assert not bags[0] and not bags[-1]
assert all(len(a ^ b) == 1 for a, b in zip(bags, bags[1:]))
assert all(any(e <= bag for bag in bags) for e in edges)
last = {}
for a in Q:
    indices = [i for i, bag in enumerate(bags) if a in bag]
    last[a] = indices[-1]
    assert indices == list(range(indices[0], last[a]+1))
    assert pred[a] <= set.union(*bags[:last[a]+1])  # P2, entire path is trunk
assert ''.join(sorted(Q, key=last.get)) == forget
width = max(map(len, bags))-1
assert width == len(Q)-1 == 5  # clique lower bound
print('width', width, 'forget', forget)

pivot = forget[0]
blockers = {a for a in bags[last[pivot]] if pivot in pred[a]}
assert pivot in U and 'z' in blockers  # R4
remaining = ''.join(a for a in Q if a not in pred[pivot])
assert remaining == 'z'
assert pred[pivot] & U == set('uvw') and pred[pivot] - U == set('xy')
assert pred['x'] & U == {'u'} and pred['y'] & U == {'v'}
right = [r['u'] | r['v'] for r in rows('uv')]
assert right == [0, 1, 1, 1] and reduce(xor, right) == 1
F0 = {frozenset([phi])}
F1 = set()
strategies = 0
for f, g in product(product(bits, repeat=2), repeat=2):
    strategies += 1
    left = [f[r['u']] ^ g[r['v']] for r in rows('uv')]
    assert reduce(xor, left) == 0 and left != right
    candidate = frozenset(restrict(phi, r | {'x': f[r['u']], 'y': g[r['v']]}) for r in rows('uvw'))
    assert any(not true(remaining, m) for m in candidate)
    F1.add(candidate)
assert strategies == 16
before = any(all(true(Q, m) for m in pi) for pi in F0)
after = any(all(true(remaining, m) for m in pi) for pi in F1)
assert before and F1 and not after
print('OR', right, 'XOR', reduce(xor, right), '; local XOR 0 for', strategies, 'strategies')
print('Lemma 12 (p. 12), R4 / Lemma 3:', before, '->', after)
# With only z left, every bad matrix rejects both constant choices.
for pi in F1:
    assert any(all(frozenset() in restrict(m, {'z': b}) for b in bits) for m in pi)
assert set(forget[2:]).isdisjoint(remaining)
print('Theorem 10 procedure (p. 16): rejects')
print('OK')
