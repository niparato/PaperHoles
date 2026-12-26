from itertools import combinations

# Product, reactants, two-objective cost.
reactions = {
    'A': ('t', ('b',), (9, 9)),
    '0': ('t', ('m1', 'm2'), (1, 1)),
    '1': ('m1', ('m3',), (1, 2)),
    '2': ('m2', ('m3',), (2, 1)),
    '3': ('m3', ('m4',), (3, 3)),
    '4': ('m4', ('b',), (1, 1)),
}
def add(*vectors):
    return tuple(map(sum, zip(*vectors)))
def feasible(start, chosen):
    pending, used = [start], set()
    while pending:
        m = pending.pop()
        if m == 'b':
            continue
        choices = [r for r in chosen if reactions[r][0] == m]
        if len(choices) != 1:
            return False
        r = choices[0]
        if r not in used:
            used.add(r)
            pending.extend(reactions[r][1])
    return used == set(chosen)
def routes(start):
    keys = tuple(reactions)
    return [frozenset(s) for n in range(len(keys)+1)
            for s in combinations(keys, n) if feasible(start, s)]
def cost(route):
    return add(*[reactions[r][2] for r in route]) if route else (0, 0)
def dominates(a, b):
    return all(x <= y for x, y in zip(a, b)) and a != b

assert all(all(x >= 0 for x in r[2]) for r in reactions.values())
# The topological order also establishes acyclicity.
order = ['t', 'm1', 'm2', 'm3', 'm4', 'b']
assert all(order.index(p) < order.index(m) for p, ms, _ in reactions.values() for m in ms)
all_routes = routes('t')
a, star = frozenset('A'), frozenset('01234')
assert set(all_routes) == {a, star}
ca, cs = cost(a), cost(star)
pareto = {r for r in all_routes if not any(dominates(cost(s), cost(r)) for s in all_routes)}
assert pareto == {star} and dominates(cs, ca)
values = {}
for m in order:
    rr = routes(m)
    assert rr
    values[m] = tuple(min(cost(r)[i] for r in rr) for i in range(2))
assert values == {'t': (8, 8), 'm1': (5, 6), 'm2': (6, 5), 'm3': (4, 4), 'm4': (1, 1), 'b': (0, 0)}
# After expanding t, b is solved and m1,m2 are frontier nodes.
pn_a = add(reactions['A'][2], values['b'])
pn_0 = add(reactions['0'][2], values['m1'], values['m2'])
pn_t = tuple(min(x, y) for x, y in zip(pn_a, pn_0))
bound_0 = tuple(x-y+z for x, y, z in zip(pn_0, pn_t, pn_t))
bounds = {m: bound_0 for m in reactions['0'][1]}
assert all(dominates(ca, bound) for bound in bounds.values())
assert any(x > y for x, y in zip(bounds['m1'], cs))
assert pn_t == ca and pn_0 == (12, 12) and bounds['m1'] == (12, 12)
assert tuple(x-y for x, y in zip(ca, cs)) == (1, 1)
# Unfolding counts the shared downstream reactions in each branch.
unfolded = add(reactions['0'][2], values['m1'], values['m2'])
assert unfolded == pn_0 and dominates(ca, unfolded)
assert all(0 <= x / 10 <= 1 for _, _, c in reactions.values() for x in c)
print('Routes:', ca, cs, 'Pareto:', cs)
print('Independent costs:', values)
print('pn(R0), pn(t), frontier bounds:', pn_0, pn_t, bounds)
print('Lemma B.2 sides:', bounds['m1'], cs, 'difference:', tuple(x-y for x,y in zip(bounds['m1'], cs)))
print('Unfolded cost:', unfolded, 'normalization divisor:', 10)
print('OK')
