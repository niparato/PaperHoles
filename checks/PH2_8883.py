from decimal import Decimal as D, getcontext

getcontext().prec = 50
gamma, beta, eps = D('0.9'), D(1), D(1)
initial = (D('0.9'), D('0.1'), D(0))
obs = (0, 0, 1)
reward = ((1, 0), (0, 6), (0, 0))
next_state = ((2, 2), (2, 2), (2, 2))
mu = (D('0.5'), D('0.5'))
S, actions = range(3), range(2)
assert 0 < gamma < 1 and beta > 0 and eps > 0
assert min(initial) >= 0 and sum(initial) == 1
assert min(mu) > 0 and sum(mu) == 1 and mu[0] == mu[1]
assert set(obs) == {0, 1} and obs[0] == obs[1] != obs[2]
assert all(next_state[s][a] == 2 and 0 <= reward[s][a] <= 6 for s in S for a in actions)
assert not any(reward[2])

# All visits after time zero are to state 2. Check the discounted flow and Bellman equations.
d = [(1-gamma)*initial[s] + gamma*(s == 2) for s in S]
V = [sum(mu[a]*reward[s][a] for a in actions) for s in S]
Q = [[reward[s][a] + gamma*V[next_state[s][a]] for a in actions] for s in S]
assert sum(d) == 1 and min(d) > 0
for t in S:
    incoming = sum(d[s]*mu[a] for s in S for a in actions if next_state[s][a] == t)
    assert d[t] == (1-gamma)*initial[t] + gamma*incoming
    assert V[t] == sum(mu[a]*Q[t][a] for a in actions)
A = [[q-V[s] for q in Q[s]] for s in S]
assert A == [[D('0.5'), D('-0.5')], [-3, 3], [0, 0]]
print('gamma, initial, d, A:', gamma, initial, d, A)


def normalize(w):
    return [x/sum(w) for x in w]


def kl(p, q):
    return sum(x*(x/y).ln() for x, y in zip(p, q))


w = [[mu[a]*(A[s][a]/beta).exp() for a in actions] for s in S]
star = [normalize(row) for row in w]
Z = list(map(sum, w))
assert Z[0] != Z[1]
print('Z:', *(f'{x:.4f}' for x in Z))
L, B, P = {}, {}, {}
for z in set(obs):
    states = [s for s in S if obs[s] == z]
    mass = sum(d[s] for s in states)

    def mean(rows):
        return [sum(d[s]*rows[s][a] for s in states)/mass for a in actions]

    bar = mean(A)
    L[z] = normalize([mu[a]*(bar[a]/beta).exp() for a in actions])
    B[z] = normalize(mean(w))
    P[z] = mean(star)
    for p in (L[z], B[z], P[z]):
        assert min(p) > 0 and abs(sum(p)-1) < D('1e-45')
    if z == 0:
        assert mass == 1-gamma and bar == [D(3)/20, -D(3)/20]
        print('mass, mean advantage:', mass, *('%d/%d' % x.as_integer_ratio() for x in bar))
    else:
        assert L[z] == B[z] == P[z] == list(mu)


def expected(f):
    return sum(d[s]*f(s) for s in S)


scores = []
for policy in (L, B, P, {0: mu, 1: mu}):
    p = [policy[z] for z in obs]
    gain = expected(lambda s: sum(p[s][a]*A[s][a] for a in actions))
    cost = expected(lambda s: kl(p[s], mu))
    assert cost <= eps
    relaxed = gain + beta*(eps-cost)
    aawr = expected(lambda s: sum(w[s][a]*p[s][a].ln() for a in actions))
    forward = expected(lambda s: kl(star[s], p[s]))
    reverse = expected(lambda s: kl(p[s], star[s]))
    assert abs(relaxed-beta*(eps+expected(lambda s: Z[s].ln())-reverse)) < D('1e-45')
    scores.append((relaxed, aawr, -forward, gain))
    print('p, (3), cost, relaxation, AAWR, projection KL:', *(f'{x:.6f}' for x in (p[0][0], gain, cost, relaxed, aawr, forward)))
for i in range(3):
    assert all(scores[i][i] > row[i] for j, row in enumerate(scores) if j != i)
assert scores[0][3] > scores[3][3] == 0 > scores[1][3]
assert P[0][0] > L[0][0] > mu[0] > B[0][0]
print('gap:', f'{L[0][0]-B[0][0]:.6f}')
print('Appendix C, D: p. 18, equations (25)-(27), (33)-(35)')
print('OK')
