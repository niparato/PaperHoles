from fractions import Fraction as F
from math import comb, log, sqrt
from collections import deque

# A finite representative of the infinite family.
k = 1
M = 16*k*k
T = (4*k)**15
eta = F(2)
n = M//4
adj = [set() for _ in range(M)]
for group in (range(n), range(3*n, 4*n)):
    for u in group:
        for v in group:
            if u != v:
                adj[u].add(v)
path = [n-1] + list(range(n, 3*n)) + [3*n]
for u, v in zip(path, path[1:]):
    adj[u].add(v); adj[v].add(u)
def distances(start):
    dist = {start: 0}
    q = deque([start])
    while q:
        u = q.popleft()
        for v in adj[u]:
            if v not in dist:
                dist[v] = dist[u]+1; q.append(v)
    return dist
all_dist = [distances(v) for v in range(M)]
assert all(len(x) == M for x in all_dist)
d = min(all_dist[u][v] for u in range(n) for v in range(3*n, 4*n))
diameter = max(max(x.values()) for x in all_dist)
assert d == M//2+1 and d >= eta*M/8
assert diameter <= M-1 and M >= 3 and M % 4 == 0
assert 4 > eta > F(8, M)
assert M**15 == T**2
# A clique has normalized edge expansion at least 1/2: check all cut sizes.
assert all(F(s*(n-s), s*(n-1)) >= F(1, 2) for s in range(1, n//2+1))
# For M clients with a common probability p and losses in [0,1],
# independence gives the following worst-case second moment for one arm.
for p in (F(1, 4), F(1, 2), F(3, 4)):
    moment = (M*p + M*(M-1)*p*p)/(M*M*p*p)
    assert p*moment <= 1
# Algebraic inequality for all p in (0,1]: p E[hat l^2]
# is at most (1+(M-1)p)/M <= 1. Sum over two arms.
assert F(1, M) + F(M-1, M) == 1
# Exponential weights: M log(2)/learning_rate + learning_rate*T
# minimizes to sqrt(4 M T log(2)); powers show the ratio tends to zero.
assert F(1, 2)*(F(2, 15)+1) == F(17, 30)
assert F(2, 3)-F(17, 30) == F(1, 10)
assert sqrt(4*M*T*log(2)) < T**(2/3)
# K <= M+1 arms: the second moment is at most (M+K-1)/M <= 2, and the learning
# rate sqrt(M log(K)/T) gives regret at most sqrt(4 M T log(K)).
for K in range(2, M+2):
    rate = sqrt(M*log(K)/T)
    assert F(M+K-1, M) <= 2
    assert M*log(K)/rate + rate*T <= sqrt(4*M*T*log(K))*(1+1e-12)
# The proof's sum is over clients, not arms, under the constant-arm policy.
proof_sum = sum(F(1) for _ in range(n+1))
assert proof_sum == 5 and proof_sum != 1
# Repair: a sum S of n fair signs has E|S| >= sqrt(n/2) (Khintchine; exact here for n < 500).
# With rewards c_t and 1-c_t the better arm earns T/2 + E|S|/2 >= T/2 + sqrt(T/8).
for signs in range(1, 500):
    mean_abs = F(signs*comb(signs-1, (signs-1)//2), 2**(signs-1))
    assert mean_abs**2 >= F(signs, 2)
power = next(e for e in range(1, 99) if (4*k)**e == T)
print(f'M={M}, T={T}, d={d}, diameter={diameter}, eta={eta}')
print(f'T=(4k)^{power}, M={M//k**2}k^2=T^({F(2, power)}); regret exponent {F(1, 2)*(F(2, power)+1)} < {F(2, 3)}')
print(f'4 > eta > 8/T^(2/15) = {F(8,M)}; clique expansion >= 1/2')
print(f'proof sum (p. 20) = {proof_sum}, claimed 1; |I_0|={n}')
print(f'upper bound sqrt(4MT log 2) about {sqrt(4*M*T*log(2)):.3f}; ratio to T^(2/3) about {sqrt(4*M*T*log(2))/T**(2/3):.6f}')
print('OK')
