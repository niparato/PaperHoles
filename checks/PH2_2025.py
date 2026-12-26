from fractions import Fraction as F
from itertools import product
from math import log, sqrt

S = A = H = 2
T = 2**40
delta = F(1, 10)
kappa = F(1, 4)
c = 4
eps = F(1, T)
B = F(2*S*A*T*H, 1) / delta
rewards = ((F(0), F(1, 4)), (F(1), F(1)))
# Rows indexed by h, state, action, next state. Unspecified rows go to s0.
def kernel(optimistic):
    p = [[[(F(1), F(0)) for a in range(A)] for s in range(S)] for h in range(H)]
    p[0][0][0] = (F(0), F(1))
    p[0][0][1] = (F(1, 2) - (eps if optimistic else 0), F(1, 2) + (eps if optimistic else 0))
    return p

def distribution(p, policy, h, state):
    if h == H:
        return {F(0): F(1)}
    a = policy[h][state]
    out = {}
    for nxt, weight in enumerate(p[h][state][a]):
        for value, mass in distribution(p, policy, h+1, nxt).items():
            x = rewards[state][a] + value
            out[x] = out.get(x, F(0)) + weight*mass
    return {x: m for x, m in out.items() if m}

def quantile(dist, q):
    acc = F(0)
    for x, mass in sorted(dist.items()):
        acc += mass
        if acc >= q:
            return x
    raise AssertionError('not a distribution')

def continuation(p, policy, h, state, action):
    out = {}
    for nxt, weight in enumerate(p[h][state][action]):
        for x, mass in distribution(p, policy, h+1, nxt).items():
            out[x] = out.get(x, F(0)) + weight*mass
    return {x: m for x, m in out.items() if m}

policies = [((a,b),(d,e)) for a,b,d,e in product(range(2), repeat=4)]
true, optimistic = kernel(False), kernel(True)
for p in (true, optimistic):
    assert all(sum(row) == 1 and min(row) >= 0 for stage in p for state in stage for row in state)
    for policy, h, s, a in product(policies, range(H), range(S), range(A)):
        dist = continuation(p, policy, h, s, a)
        assert sum(dist.values()) == 1 and min(dist.values()) >= kappa
assert all(0 <= r <= 1 for state in rewards for r in state)
assert c >= max(2, sqrt(2*log(float(F(S*A*T*H*(2*S-2), 1)/delta))/log(float(B))))
# Under the simultaneous Hoeffding event, the L1 distance of the perturbed
# row is at most 2 sqrt(log(B)/n) + 2/T; compare it with the radius.
assert 2/T <= 2*sqrt(log(float(B))/T)
assert c*sqrt(log(float(B))) >= 1 # unvisited empirical zero row
values_true = [quantile(distribution(true, p, 0, 0), F(1,2)) for p in policies]
values_opt = [quantile(distribution(optimistic, p, 0, 0), F(1,2)) for p in policies]
assert max(values_true) == 1
assert max(v for p,v in zip(policies,values_true) if p[0][0] == 1) == F(1,2)
assert max(v for p,v in zip(policies,values_opt) if p[0][0] == 1) == F(5,4)
# Irrespective of the model, an initial action a has total reward at most 1.
assert max(rewards[0][0] + x for x in rewards[0]+rewards[1]) == 1
regret = F(T-1, 2)
bound = 2*c*H*(2/float(kappa))**H*sqrt(S*A*T*H*log(float(B))) + (2/float(kappa))**H*H*sqrt(2*(1-(float(kappa)/2)**(2*H))/(4/float(kappa)**2-1)*T*log(2/float(delta)))
assert float(regret) > bound
# Lemma 7: the two continuation laws put mass 1/2 and 1/2-eps at 0.
mu = continuation(true, policies[0], 0, 0, 1)
nu = continuation(optimistic, policies[0], 0, 0, 1)
assert mu == {F(0): F(1,2), F(1): F(1,2)}
assert nu == {F(0): F(1,2)-eps, F(1): F(1,2)+eps}
points = sorted(set(mu) | set(nu))
cdf_mu = cdf_nu = F(0)
w1 = F(0)
for x, y in zip(points, points[1:]):
    cdf_mu += mu.get(x, F(0))
    cdf_nu += nu.get(x, F(0))
    w1 += abs(cdf_mu - cdf_nu) * (y - x)
assert w1 == eps
lhs = abs(quantile(nu,F(1,2))-quantile(mu,F(1,2)))
jump = mu[F(0)]
rhs = 2*w1/jump
assert lhs > rhs
failure = delta**2 / (128*T)
assert 1-failure > 2*delta
print('T =', T, 'B =', int(B), 'epsilon = 1/', T, sep=' ')
print('regret >=', float(regret))
print('bound = about', f'{bound:.2f}')
print('ratio = about', f'{float(regret)/bound:.2f}')
print('failure probability <= delta^2/(128T) =', failure, '= about', f'{float(failure):.3g}')
print('Lemma 7: left =', lhs, 'right =', rhs, '= 1/', int(1/rhs), sep=' ')
print('OK')
