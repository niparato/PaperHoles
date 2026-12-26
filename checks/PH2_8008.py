from fractions import Fraction as F
from itertools import product
from math import erfc, exp, log, sqrt

states = 'gbt'
actions = (0, 1)
classes = dict(zip(product(states, actions), range(1, 7)))
Gamma = len(set(classes.values()))
assert Gamma == len(states) * len(actions)


def step(w, h, s, a):
    reward = int(s == 't')
    if s == 'g':
        if h > len(w) or a != w[h-1]:
            s = 'b'
        elif h == len(w):
            s = 't'
    return s, reward


def optimal(w):
    H = 2 * len(w)
    v = dict.fromkeys(states, 0)
    for h in range(H, 0, -1):
        q = {}
        for (s, a), c in classes.items():
            dest, r = step(w, h, s, a)
            assert dest in states and 0 <= r <= 1
            assert s == 'g' or dest == s
            assert q.setdefault(c, r + v[dest]) == r + v[dest]
        v = {s: max(q[classes[s, a]] for a in actions) for s in states}
    return v['g']


# Enumerate histories for every surviving-path guess sequence at small L.
L = 5
words = list(product(actions, repeat=L))
for guess in words:
    histories = {}
    for w in words:
        s = 'g'
        path = []
        total = 0
        for h, a in enumerate(guess + (0,) * L, 1):
            s, r = step(w, h, s, a)
            path.append(s)
            total += r
        assert total == (L if guess == w else 0)
        histories.setdefault(tuple(path), []).append(w)
    for path, group in histories.items():
        known = path.index('b') + 1 if 'b' in path else L
        assert len({w[:known] for w in group}) == 1
        assert len(group) == 2**(L-known)
    for m in range(1, L):
        jumps = sum(len(group) for path, group in histories.items() if path[m-1] == 'g')
        assert F(jumps, len(words)) == F(1, 2**m)

# Exact finite instance on the subsequence N = K^8. The value check
# uses complementary words; no particular word is assumed hard.
K = 2**10
N = K**8
L = K // 2
H = 2*L
assert K**8 <= N < (K+1)**8 and 0 < H <= K
for bit in actions:
    value = optimal((bit,) * L)
    assert value == L
trials = N*(K+1)
m = (4*trials - 1).bit_length()
B = (L-1)//m
assert 2**(m-1) < 4*trials <= 2**m
assert 1 < B <= K+1 and B*m < L <= (B+1)*m
jump = F(trials, 2**m)
assert jump <= F(1, 4)
lower = F(3, 4)*N*value*(B-1)
assert (1-jump)*N*value*(B-1) >= lower > 0
print('Algorithms pp. 13, 15:', N, K, H, Gamma, value, m, B, jump, lower)

# (37): one agent in a class in episode k-1, all N agents in it in episode k.
# The left side is then >= N/2, the last bound is 2HK sqrt(Gamma N). Compare squares.
left = N * F(1, 1*(1+1))
middle_sq = 4 * K**4 * Gamma * N          # (2 N^(1/4) sqrt(6N))^2 with N = K^8
bound_sq = 4 * (H*K)**2 * Gamma * N
assert left**2 > middle_sq >= bound_sq
print('(37) p. 26: left >= N/2 =', left, '; squares:', left**2, '>', middle_sq, '>=', bound_sq)

# Powers of N, ignoring logs. B has the power of L since m is logarithmic.
k = F(1, 8)
h = ell = k
loss = 1 + ell + ell
bound8 = F(5, 2)*h + (k+1)/2
bound9 = k + F(5, 2)*h + F(1, 2)
print('lower, (8), (9):', loss, bound8, bound9)
assert loss > max(bound8, bound9)


# Fixed horizon H = 2, K = 1: the update on p. 19 with the data of episode 0.
# Start value of an action with n visits, before the cap H:
#   H + (bonus - (H - V) + Z)/(1+n),  bonus >= 2H sqrt(log(2KHN/delta)/n) by (7),
#   Z normal with variance <= beta/(1+n), V = value of the next state,
#   H - V <= (H + |Z'|)/(1+n'), Z' normal with variance <= beta, n' visits there.
def fixed_horizon(N, delta=0.01):
    H, K = 2, 1
    beta = H**3 / 2 * log(2*H*Gamma*K)
    logn = log(2*K*H*N/delta)
    tail = lambda x: erfc(x / sqrt(2)) / 2
    # n >= N/4, n' >= N/8 (Hoeffding) and |Z'| <= 10 sqrt(beta), except with probability rare
    rare = 2*exp(-N/8) + 4*exp(-N/32) + 8*tail(10)
    gap = (H + 10*sqrt(beta)) * 8/N * sqrt(1+N)
    miss = rare + 2*tail((2*H*sqrt(logn) - gap) / sqrt(beta))
    regret = N * (0.5 - miss)             # ties: averaged over the two labelings
    # explicit bound at the end of the proof of Theorem 2 (p. 18), epsilon = 0
    bound = (8*K*H**2*sqrt(Gamma*N*logn) + 32*H**2*sqrt(K*Gamma*N*log(H*K*N/delta))
             + 2*K*H**2.5*Gamma*sqrt(N*log(2*K*H*Gamma)*logn))
    return miss, regret, bound


for e in (8, 12, 16):
    miss, regret, bound = fixed_horizon(10**e)
    assert miss < 1e-6 and regret > bound
    print(f'H=2, K=1, update p. 19, N=10^{e}: not both capped <= {miss:.1e}, '
          f'regret >= {regret:.4e} > {bound:.4e}')
print('OK')
