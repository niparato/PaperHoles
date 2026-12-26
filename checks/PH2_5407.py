from fractions import Fraction as F
from itertools import product
from math import isclose, log

T = 2
p = F(1, 100)
b, g = 'B', 'G'
x = 'start'
branches = (b, g)
# Action 0 chooses B or succeeds; action 1 chooses G or fails.
r = {x: (F(21, 40), 0), b: (1, 0), g: (1, 0)}
old = {x: p, b: F(1, 2), g: F(1, 2)}
new = {x: F(11, 10)*p, b: F(9, 20), g: old[g]}
pi, prime = [{s: (q, 1-q) for s, q in policy.items()} for policy in (old, new)]
assert all(0 <= v <= 1 for row in r.values() for v in row)
for policy in (pi, prime):
    assert policy.keys() == r.keys()
    assert all(min(row) > 0 and sum(row) == 1 for row in policy.values())
ratios = [prime[s][i]/pi[s][i] for s in r for i in range(2)]
assert min(ratios) == F(9, 10) and max(ratios) == F(11, 10)
print('Theorem 2 (9), (23) p. 13; Lemma 3 (17), (21) p. 12; KL bound (10), trust region (11)')
print('p, rewards, policies, ratio range:', p, r[x][0], new[b], min(ratios), max(ratios))

paths = list(product(range(2), repeat=T))
def evaluate(policy):
    law = [policy[x][i]*policy[branches[i]][j] for i, j in paths]
    assert sum(law) == 1 and min(law) > 0
    rho = {x: sum(law)}
    for s in branches:
        rho[s] = sum(w for w, (i, j) in zip(law, paths) if branches[i] == s)
    assert sum(rho.values()) == T
    J = sum(w*(r[x][i]+r[branches[i]][j]) for w, (i, j) in zip(law, paths))
    return law, rho, J

P, rho, J = evaluate(pi)
D, visits, actual = evaluate(prime)
assert rho[x] == visits[x] == 1
V, A, mean = {}, {}, {}
for s in (b, g, x):
    Q = [reward + (V[branches[i]] if s == x else 0) for i, reward in enumerate(r[s])]
    V[s] = sum(q*w for q, w in zip(Q, pi[s]))
    A[s] = [q-V[s] for q in Q]
    mean[s] = sum(a*w for a, w in zip(A[s], prime[s]))
    print(s, 'A:', *A[s], 'mean:', mean[s])
assert V[x] == J
eps = max(abs(a) for row in A.values() for a in row)
assert eps == A[x][0] == (1-p)*r[x][0]
L = J + sum(rho[s]*mean[s] for s in r)
assert actual == J + sum(visits[s]*mean[s] for s in r)
assert L-J == p/400 and actual-J == -p/400
print('epsilon, gains:', eps, L-J, actual-J)

def tv(a, c):
    return sum(abs(u-v) for u, v in zip(a, c))/2

diff = [v-u for u, v in zip(P, D)]
alpha = tv(P, D)
assert diff == [k*p/200 for k in (-1, 21, -10, -10)]
assert alpha == 21*p/200 and L-actual == alpha/21
scale = alpha.denominator
print('trajectory changes:', tuple(int(d*scale) for d in diff), '/', scale, 'TV:', alpha, 'gap:', L-actual)
penalty = 2*eps*T*alpha**2
bound = L-penalty
assert actual < J < bound
print('penalty, guaranteed gain, shortfall:', penalty, bound-J, bound-actual)
state_tv = tv(rho.values(), visits.values())  # start has identical mass
beta = max(tv(pi[s], prime[s]) for s in r)
assert state_tv == p/10 <= alpha
assert beta == tv(pi[b], prime[b])
assert 2*eps*alpha < abs(mean[b]) <= 2*eps*beta
assert max(map(abs, mean.values())) <= eps
print('state TV, max action TV, invalid bound:', state_tv, beta, 2*eps*alpha)

# The gap is alpha/21 for every small p, so no constant in front of alpha^2 helps.
for q in (p, p/100, p/10**4):
    q2 = F(11, 10)*q
    law_old = [q/2, q/2, (1-q)/2, (1-q)/2]
    law_new = [q2*new[b], q2*(1-new[b]), (1-q2)/2, (1-q2)/2]
    a_q, gap_q = tv(law_old, law_new), (q2-q)*abs(mean[b])
    assert a_q == 21*q/200 and gap_q == a_q/21
    print('p, TV, gap/TV:', q, a_q, gap_q/a_q)

# Last bound in (10): J(pi') >= L - eps*T*KL, with KL between the trajectory laws, old law first.
def kl(a, c):
    return sum(u*log(u/v) for u, v in zip(a, c))

d = {s: kl(pi[s], prime[s]) for s in r}
kappa = [d[x], sum(rho[s]*d[s] for s in branches)]
KL = kl(P, D)
assert isclose(sum(kappa), KL, rel_tol=1e-9)
assert all(-log(1-(mean[s]/eps)**2) <= 2*d[s] for s in (x, b)) and mean[g] == 0
assert L-actual < eps*(kappa[0]+2*kappa[1]) < eps*T*KL
print('KL, KL penalty, gap:', KL, eps*T*KL, L-actual)
print('OK')
