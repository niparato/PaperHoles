from fractions import Fraction as F
from itertools import product

H = K = 2
gamma = F(1, 2)
grid = [F(i, K) for i in range(K + 1)]
intervals = list(zip(grid, grid[1:]))
quota = [b - a for a, b in intervals]


def phi(p):
    return max(0, 2*p - 1)


weights = [phi(b) - phi(a) for a, b in intervals]
assert 0 < gamma < 1 and H > 0
assert grid[0] == phi(0) == 0 and grid[-1] == phi(1) == 1
assert min(quota) > 0 and min(weights) >= 0 and sum(weights) == 1
# The only possible interior breakpoint of phi is the zero of 2p-1.
kink = F(1, 2)
assert kink in grid and weights == [0, 1]
assert all(b <= kink or a >= kink for a, b in intervals)
print('Proposition 1, (10)-(12), Appendix F.2 p. 17; weights', weights)

# Each action lists (successor, probability, raw reward).
half = F(1, 2)
mdp = {
    's': [[('x', 1, 1)], [('x', half, 0), ('y', half, 0)]],
    'x': [[('u', 1, 4)], [('u', half, 0), ('v', half, 16)]],
    'y': [[('u', 1, 20)]],
}
terminal = {'u', 'v'}
for s, actions in mdp.items():
    assert actions and s not in terminal
    for a, row in enumerate(actions):
        assert sum(p for _, p, _ in row) == 1
        assert len({z for z, _, _ in row}) == len(row)
        for z, p, r in row:
            assert p > 0 and (z in mdp if s == 's' else z in terminal)
            assert isinstance(r, int) and r >= 0
            print(s, a, z, p, 'reward', r, 'discounted', gamma**(s != 's') * r)


def slices(atoms):
    totals = [0]*K
    c = 0
    for value, mass in sorted(atoms, reverse=True):
        for i, (a, b) in enumerate(intervals):
            totals[i] += value * max(0, min(b, c + mass) - max(a, c))
        c += mass
    assert c == 1
    return tuple(v/q for v, q in zip(totals, quota))


def score(vector):
    return sum(w*v for w, v in zip(weights, vector))


def backup(s, a, t, children):
    return slices([(gamma**t*r + v, p*q) for z, p, r in mdp[s][a]
                   for v, q in zip(children[z], quota)])


zero = (0,)*K
children = {s: zero for s in terminal}
chosen = {}
for t, states in [(1, 'xy'), (0, 's')]:
    for s in states:
        options = [backup(s, a, t, children) for a in range(len(mdp[s]))]
        scores = list(map(score, options))
        assert scores.count(max(scores)) == 1
        chosen[s] = scores.index(max(scores))
        children[s] = options[chosen[s]]
        for v in options:
            print(s, tuple(map(str, v)), 'score', score(v))

values = {}
for a, b in product(range(len(mdp['s'])), range(len(mdp['x']))):
    policy = {'s': a, 'x': b, 'y': 0}
    law = {}
    for z, p, r in mdp['s'][a]:
        for _, q, u in mdp[z][policy[z]]:
            g = r + gamma*u
            law[g] = law.get(g, 0) + p*q
    c = value = 0
    for g, p in sorted(law.items(), reverse=True):
        value += g*(phi(c+p) - phi(c))
        c += p
    assert c == 1
    fixed = {z: backup(z, policy[z], 1, children) for z in 'xy'}
    root = backup('s', a, 0, fixed)
    assert root == slices(law.items()) and score(root) == value
    values[a, b] = value
    print((a, b), {str(g): str(p) for g, p in law.items()}, tuple(map(str, root)), value)

returned = values[chosen['s'], chosen['x']]
assert returned == score(children['s']) == 3
assert list(values.values()) == [3, 1, 2, 4]
assert returned < max(values.values())
assert score(backup('x', 0, 1, children)) > score(backup('x', 1, 1, children))
assert values[1, 0] < values[1, 1]
print('gap', max(values.values()) - returned)
print('OK')
