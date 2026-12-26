from fractions import Fraction as F
from itertools import combinations, permutations
from math import isqrt, log, sqrt

power = 120
T = 2**power
root = 2**(power//3)
assert root**3 == T and isqrt(T)**2 == T
scale = 32
e = F(1, scale*root)
arms = (1, 2, 3)
K = len(arms)
pairs = list(combinations(arms, 2))
eta = alpha = cap = 1
B = len({eta})
gamma = (2*eta-1)**2
assert 0 <= eta <= 1 and gamma > 0 and alpha > 0 and T > len(pairs)
P, scores, gaps = {}, {}, {}
for s in (1, -1):
    p = {(1, 2): F(1, 2), (2, 3): F(3, 4), (1, 3): F(3, 4)+s*e}
    p.update({(j, i): 1-v for (i, j), v in p.items()})
    for i, j in permutations(arms, 2):
        assert 0 < p[i, j] < 1 and p[i, j]+p[j, i] == 1
        assert eta*p[i, j]+(1-eta)*p[j, i] == p[i, j]
    P[s] = p
    a = scores[s] = {i: sum(p[i, j] for j in arms if j != i)/(K-1) for i in arms}
    assert list(a.values()) == [F(5, 8)+s*e/2, F(5, 8), F(1, 4)-s*e/2]
    best = max(a, key=a.get)
    assert best == (1 if s == 1 else 2)
    gaps[s] = {i: a[best]-a[i] for i in arms}
    assert min(v for i, v in gaps[s].items() if i != best) == e/2
    print(s, 'Borda', a)

assert {ij for ij in P[1] if P[1][ij] != P[-1][ij]} == {(1, 3), (3, 1)}
cost = (gaps[1][1]+gaps[1][3])/2
base = cost-e/2
assert cost >= base == F(3, 16)
cut = root**2
q = P[-1][1, 3]
variance = q*(1-q)
assert variance >= F(1, 8)
chi = (P[1][1, 3]-q)**2/variance
factor = 2**2/F(1, 8)
kl = factor*e**2*cut
assert chi*cut <= kl == F(1, 32)
tv = F(1, 8)
assert tv**2 == kl/2
error_sum = 1-tv
rare = (e/4)*error_sum/2
lower = min(base*cut/T, rare)
assert lower == rare == F(7, 2048*root)
print(f'T=2^{power}, e=T^(-1/3)/{scale}, cost >= {base}, KL factor {factor}, KL <= {kl}')
print('TV <=', tv, 'error sum >=', error_sum, 'rare/e', rare/e, 'lower coefficient', lower*root)

# Integral bound from the initialization length; log(2) < 1.
h = F(1, len(pairs))
logT = power
assert B == 1 and gamma == 1 and alpha == 1
first = cap*(K*(K-1)+2*h)
rad = F(2*B*K, K-1)
assert first <= 7 and 4*alpha*logT <= 22**2 and rad <= 2**2
log_term = 2*alpha*logT
upper = F(7, T)+22*(F(1+log_term, T)+F(2, isqrt(T)))
assert lower > 81*upper
print(f'(15): H <= {h}, first numerator {first} <= 7, multiplier <= 22, 1 + log term <= {1+log_term}')
print(f'lower {float(lower):.4e}, upper {float(upper):.4e}, ratio > {lower//upper}')

# Appendix F, p. 22: initialize once per pair, lower index wins.
history = pairs.copy()
def ucb():
    u = {}
    for i, j in permutations(arms, 2):
        wins = history.count((i, j))
        n = wins+history.count((j, i))
        r = sqrt(alpha*log(len(history))/n)
        u[i, j] = min(cap, wins/n+r)
    return {i: sum(u[i, j] for j in arms if i != j)/(K-1) for i in arms}

assert set(ucb().values()) == {1}
history.append((1, 2))
u = ucb()
r = sqrt(log(4)/2)
assert u[1] == u[3] == 1 and u[2] == (1+r)/2 < 1
chosen = sorted(arms, key=u.get, reverse=True)[:2]
assert chosen == [1, 3]
history.append(tuple(chosen))
assert all(P[1][ij] > 0 for ij in history)
u = ucb()
r = sqrt(log(5)/2)
assert u[1] == 1 and u[2] == u[3] == (1+r)/2 < 1
chosen = sorted(arms, key=u.get, reverse=True)[:2]
assert chosen == [1, 2]
lhs = sum(gaps[1][i] for i in chosen)/2
assert lhs == e/4
change = sum(u[i]-u[1] for i in chosen)/2
print('(10)-(14), p. 22, (33)(a):', lhs, float(lhs)+change)
assert change < 0
print('OK')
