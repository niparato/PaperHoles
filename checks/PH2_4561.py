from fractions import Fraction as Q
from itertools import product

bits = (0, 1)
bit = {'I': 0, 'S0': 0, 'S1': 1, 'E': 0}
actions = 'CFG'
guess = {'C': 0, 'F': 0, 'G': 1}
gamma = Q(1, 2)
initial = {('I', 0): 1}  # state and static type
# The human action and type are singletons, suppressed below.

def transition(s, a):
    return {'S0': Q(1, 2), 'S1': Q(1, 2)} if s == 'I' else {'E': 1}


def reward(s, a):
    return int(s in ('S0', 'S1') and guess[a] == bit[s])


def noisy(b):
    return {b: Q(3, 4), 1-b: Q(1, 4)}


def observations(s, a):
    b = bit[s]
    if a == 'C':
        return {('c'+str(y), y): p for y, p in noisy(b).items()}
    return {('f'+str(b), 0): 1}


def distribution(d):
    return min(d.values()) >= 0 and sum(d.values()) == 1


def marginal(s, a, player):
    out = {}
    for pair, p in observations(s, a).items():
        x = pair[player]
        out[x] = out.get(x, 0) + p
    return out


assert distribution(initial) and 0 <= gamma <= 1
f = {'c0': 0, 'c1': 1, 'f0': 0, 'f1': 0}
for s, a in product(bit, actions):
    t = transition(s, a)
    assert distribution(t) and t.keys() <= bit.keys() and t == transition(s, 'F')
    assert reward(s, 'C') == reward(s, 'F')
    if s in ('I', 'E'):
        assert reward(s, a) == 0
    o = observations(s, a)
    assert distribution(o) and all(f[h] == y in bits for h, y in o)
    if a != 'C':
        assert marginal(s, a, 0) == marginal(s, 'F', 0)
        assert marginal(s, a, 1) == {0: 1}
    # Garble F to each pure first rule; mixing these kernels handles any mixture.
    out = {}
    for h, mass in marginal(s, 'F', 0).items():
        kernel = {'c'+str(y): p for y, p in noisy(int(h[1])).items()} if a == 'C' else {h: 1}
        assert distribution(kernel)
        for x, p in kernel.items():
            out[x] = out.get(x, 0) + mass*p
    assert out == marginal(s, a, 0)

start, theta = next(iter(initial))
prior = transition(start, 'F')
assert set(prior) == {'S0', 'S1'} and all(p == Q(1, 2) for p in prior.values())
assert all(transition(s, a) == {'E': 1} for s, a in product((*prior, 'E'), actions))
# A common positive-mass input cannot be mapped to disjoint outputs.
for player in (0, 1):
    source, target = ('C', 'F') if player == 0 else ('F', 'C')
    x, y = [marginal(s, source, player) for s in prior]
    u, v = [marginal(s, target, player) for s in prior]
    if player == 0:
        assert all(x[h]*y[h] > 0 for h in ('c0', 'c1')) and u.keys().isdisjoint(v)
    else:
        assert x == y and u != v

value = {}
for a in actions:
    # Optimize separately at each local history (a,y). Randomization averages payoffs.
    best = 0
    for y in bits:
        weights = {s: p*marginal(s, a, 1).get(y, 0) for s, p in prior.items()}
        mass = sum(weights.values())
        if not mass:
            continue
        scores = {g: sum(w*reward(s, g) for s, w in weights.items()) for g in actions}
        top = max(scores.values())
        assert top/mass == (Q(3, 4) if a == 'C' else Q(1, 2))
        assert scores['G' if y else 'F'] == top
        best += top
    value[a] = reward(start, a) + gamma*best
    print(a, 'accuracy', best, 'value', value[a])
optimal = {a for a in actions if value[a] == max(value.values())}
base = value['F']
slope = value['C'] - base
assert value['G'] == base == Q(1, 4) and slope == Q(1, 8)
assert optimal == {'C'} and value['C'] == Q(3, 8) and 'F' not in optimal
# Definition 3.5: fix any opening message before the draw. After F,
# H sends its full observation with the guess; A receives it at E.
for opening in f:
    histories = {}
    for s, p in prior.items():
        for (h, y), mass in observations(s, 'F').items():
            scores = histories.setdefault((y, opening), dict.fromkeys(actions, 0))
            for g in actions:
                scores[g] += p * mass * reward(s, g)
                assert transition(s, g) == {'E': 1} and h == 'f'+str(bit[s])
    assert gamma * sum(max(scores.values()) for scores in histories.values()) == base
print('Definitions 2.1, 3.1, 3.4, 3.5, 4.6; Theorem 4.7 (p. 6), Appendix B.5 (p. 17)')
print('V(p) =', base, '+ p *', slope, 'gap', slope)
print('OK')
