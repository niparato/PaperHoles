from fractions import Fraction as F
from itertools import product


def probability(x):
    return min(x) >= 0 and sum(x) == 1


def mix(weight, policy, base):
    return tuple(weight*a + (1-weight)*b for a, b in zip(policy, base))


agents = range(1, 11)
K = {1}
budget = {j: F(1, 2) if j in K else F(0) for j in agents}
assert K <= set(agents) and len(K) == 1
assert all(0 <= b <= 1 and (b > 0) == (j in K) for j, b in budget.items())
mean = sum(budget.values()) / len(agents)
factor = 2  # 2^(1/p) at p = 1
E, X = factor*budget[1], factor*mean
assert (E, X) == (1, F(1, 10))
A = range(2)
mu = (1,)
beta = nu0 = (F(1, 2), F(1, 2))
gamma = F(9, 10)
assert 0 <= gamma < 1 and all(map(probability, (mu, nu0, beta)))
reward = 1
transition = (1,)
assert probability(transition) and transition == mu
V = reward / (1-gamma)
Q = {(i, a): reward + gamma*transition[0]*V for i, a in product(A, repeat=2)}
assert set(Q.values()) == {V} and V == 10
norm = max(map(abs, Q.values()))


def B(pi, nu):
    return sum(pi[i]*nu[a]*q for (i, a), q in Q.items())


vertices = [(1, 0), (0, 1)]
base = B(beta, nu0)
assert base == V
values = []
# Independent simplex vertices cover even unrestricted field distributions
# by bilinearity. Also check the mixture in (7) and all empirical counts.
fields = [(F(k, len(agents)), 1-F(k, len(agents))) for k in range(len(agents)+1)]
for alpha in vertices:
    pi = mix(budget[1], alpha, beta)
    assert probability(pi) and sum(abs(a-b) for a, b in zip(pi, beta)) <= E
    for field in vertices:
        nu = mix(mean, field, nu0)
        assert probability(nu) and sum(abs(a-b) for a, b in zip(nu, nu0)) <= X
        assert B(pi, nu) == V
    for nu in fields:
        assert probability(nu)
        values.append(B(pi, nu))
assert min(values) == max(values) == base
lhs = V-min(values)
rhs = V-base+(E+X+E*X)*norm
assert lhs == 0 and rhs-lhs == 12


def ball(radius):
    return [(s*radius*u, s*radius*v) for u, v in vertices for s in (-1, 1)]


# Each term is affine in either deviation with the other held fixed.
terms = [(B(x, nu0), B(beta, y), B(x, y)) for x, y in product(ball(E), ball(X))]
joint = min(map(sum, terms))
separate = tuple(map(min, zip(*terms)))
assert joint == -10 and separate == (-10, -1, -1)
assert lhs < V-base-joint < V-base-sum(separate) == rhs
print('Proposition 4.2 p. 5; Assumptions 3.1, 3.2, 3.4; A.4 pp. 14-15; Proposition 4.5 p. 18')
print('N, budget, mean, radii:', len(agents), budget[1], mean, E, X)
print('gamma, V, Q norm, baseline, minimum:', gamma, V, norm, base, min(values))
print('lhs, rhs, gap:', lhs, rhs, rhs-lhs)
print('joint, individual minima, sum:', joint, *separate, sum(separate))
print('OK')
