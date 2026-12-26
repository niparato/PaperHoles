from fractions import Fraction as F
from math import inf, isclose, log, log1p

# Rewards in units of log 2. The last three states are absorbing.
actions = 'AB'
last = 'xyz'
states = 's' + last
half = F(1, 2)
prior = {s: {a: half for a in actions} for s in states}
tau = {('s', 'A'): {'x': half, 'y': half}, ('s', 'B'): {'z': F(1)}}
tau.update({(s, a): {s: F(1)} for s in last for a in actions})
r = {(s, a): n for s, n in zip(states, (0, 0, -6, -1)) for a in actions}


def distribution(d):
    return sum(d.values()) == 1 and min(d.values()) > 0


for s in states:
    assert distribution(prior[s])
    for a in actions:
        row = tau[s, a]
        assert distribution(row) and row.keys() <= set(last)
        assert isinstance(r[s, a], int) and r[s, a] <= 0


def evaluate(pi):
    success, value, updated = {}, {}, {}
    for s in last + 's':
        weight, reward = {}, {}
        for a in actions:
            q = F(2) ** r[s, a]
            reward[a] = r[s, a]
            if s == 's':
                row = tau[s, a]
                q *= sum(p * success[t] for t, p in row.items())
                reward[a] += sum(p * value[t] for t, p in row.items())
            weight[a] = pi[s][a] * q
        success[s] = sum(weight.values())
        value[s] = sum(pi[s][a] * reward[a] for a in actions)
        updated[s] = {a: w / success[s] for a, w in weight.items()}
        assert distribution(updated[s])
    factors = [weight[a] / pi['s'][a] for a in actions]
    return success['s'], value['s'], updated, factors, reward


s0, j0, pi1, factors, returns = evaluate(prior)
s1, j1, _, _, _ = evaluate(pi1)
assert all(pi1[s] == prior[s] for s in last)
assert factors == [F(65, 128), F(1, 2)]
assert returns == {'A': -3, 'B': -1}
assert pi1['s']['A'] == F(65, 129) > prior['s']['A']
assert j0 == -2 and j1 == F(-259, 129) and j1 - j0 == F(-1, 129) < 0
assert s1 == F(8321, 16512) > s0 == F(129, 256)
print('Definition 5.3, Proposition 5.4; Proposition A.7 pp. 16-17')
print('y reward: -log', 2 ** -r['y', 'A'])
print('success factors:', *factors, 'returns in log 2 units:', returns)
print('updated policy:', pi1['s'])
print('J0, J1, difference in log 2 units:', j0, j1, j1 - j0)
print('exp V before and after:', s0, s1)

# One decision, one state. Rewards in units of log 3.
r3 = {'A': 0, 'B': -1}
assert all(isinstance(v, int) and v <= 0 for v in r3.values())
factor = {a: F(3) ** r3[a] for a in actions}


def log_fraction(x):
    return log(x.numerator) - log(x.denominator)


def forward(q, b):
    if b in (0, 1) and 0 < q < 1:
        return inf
    return q * log_fraction(q / b) + (1-q) * log_fraction((1-q) / (1-b))


print('Proposition 5.5, Definition 4.12, Corollary 5.11, Appendix E.4')
pi = prior['s']
for i in range(1, 6):
    weights = {a: pi[a] * factor[a] for a in actions}
    pi = {a: weights[a] / sum(weights.values()) for a in actions}
    q = pi['B']
    assert distribution(pi) and q == F(1, 1 + 3**i)
    assert forward(q, 0) == forward(q, 1) == inf
    h = -q * log(q) - (1-q) * log(1-q)
    assert 0 < h <= log(2) < log(3)
    for k in (i, 9**i):  # inverse temperature
        b = factor['B']**k / sum(f**k for f in factor.values())
        assert b == F(1, 1 + 3**k)
        kl = forward(q, b)
        assert isclose(kl, q*k*log(3) + log1p(F(1, 3**k)) - h, abs_tol=1e-14)
        if k == i:
            assert q == b and kl == 0
        else:
            assert kl >= (F(9**i, 1 + 3**i) - 1) * log(3) > 0
    print('i, q, KL at inverse temperatures i and 9^i:', i, q, 0, kl)
print('OK')
