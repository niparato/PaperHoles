from collections import defaultdict
from fractions import Fraction as F
from itertools import product

half = gamma = F(1, 2)
zero = (0, 0)
# Each action lists (probability, successor, reward).
model = {
    's': {'go': [(half, 'v', zero), (half, 'd', zero)]},
    'd': {'go': [(1, 'v', zero)]},
    'v': {'X': [(1, 'z', (3, 0))], 'Y': [(1, 'z', (0, 3))]},
    'z': {'stay': [(1, 'z', zero)]},
}
assert 0 < gamma < 1 and len(model) == 4
for actions in model.values():
    assert actions
    for outcomes in actions.values():
        assert sum(q for q, _, _ in outcomes) == 1
        for q, state, r in outcomes:
            assert q > 0 and state in model
            assert len(r) == 2 and all(0 <= x <= 3 for x in r)
assert model['z'] == {'stay': [(1, 'z', zero)]}


def u(x, y):
    return x + y**2


def law(state, policy, t=0):
    if state == 'z':
        return {zero: F(1)}
    dist = defaultdict(F)
    for a, outcomes in model[state].items():
        p = 1
        if state == 'v':
            p = policy[t] if a == 'X' else 1 - policy[t]
        assert 0 <= p <= 1
        if p:
            for q, nxt, r in outcomes:
                for g, w in law(nxt, policy, t + 1).items():
                    dist[tuple(x + gamma*y for x, y in zip(r, g))] += p*q*w
    assert sum(dist.values()) == 1 and min(dist.values()) > 0
    return dist


print('Theorem 8(2) p. 30; Theorem 5 p. 21; Definition 20; all policies p. 29; equation (45); proof p. 31')
# Every path has at most one choice. Deterministic choices exhaust its support.
for state in model:
    mixed = law(state, (half,)*3)
    possible = set()
    for policy in product((0, 1), repeat=3):
        possible.update(law(state, policy))
    assert possible == set(mixed)
    assert all(0 <= x <= 3 for g in possible for x in g)
    print(state, 'support:', ', '.join(f'({x},{y})' for x, y in sorted(possible)))

values = {}
for t in (1, 2):
    for a in ('X', 'Y'):
        r = model['v'][a][0][2]
        values[t, a] = u(*(gamma**t*x for x in r))
        print(t, a, values[t, a])
assert values[1, 'Y'] > values[1, 'X'] and values[2, 'X'] > values[2, 'Y']

# Conditional randomisation averages the deterministic choices on each branch.
esr = {}
for early, late in product((0, 1), repeat=2):
    dist = law('s', (0, early, late))
    esr[early, late] = sum(q*u(*g) for g, q in dist.items())
    assert esr[early, late] == sum(half*values[t, 'X' if p else 'Y']
                                   for t, p in enumerate((early, late), 1))
opt = max(esr.values())
assert opt == esr[0, 1] == F(3, 2)
# A stationary policy has the same mixing coefficient on both branches.
x, y = esr[1, 1], esr[0, 0]
stat = max(x, y)
assert x == F(9, 8) and stat == y == F(45, 32)
assert opt > stat and opt - stat == F(3, 32)
print('stationary endpoints:', x, y, 'stationary maximum:', stat)
print('unrestricted maximum:', opt, 'gap:', opt - stat)
print('OK')
