from fractions import Fraction as F
from math import exp, log, sqrt, pi


def identity(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


X, Y = identity(3), identity(1)
dx, dy = len(X), len(Y)
M, N = len(X[0]), len(Y[0])
K = M*N
p, delta, gap = F(2, 3), F(1, 100), F(1, 1000)
T = 10**14
sigma, noise = 1, 0
assert F(1, 2) < p < 1 and 0 < delta < 1 and T > 0
assert noise == 0 and sigma > 0  # conditional mgf = 1 for all lambda
for A in X, Y:
    assert tuple(tuple(dot(x, y) for y in A) for x in A) == identity(len(A))
dhx, dhy = M-dx, N-dy
assert dhx == dhy == 0
D = (dx+dhx)*(dy+dhy)
Z = tuple(tuple(a*b for b in y for a in x) for x in zip(*X) for y in zip(*Y))
theta = (0, 0, gap)
means = tuple(dot(z, theta) for z in Z)
assert means == theta and max(map(abs, means)) <= 1
assert means.index(max(means)) != 0 and max(means) > 0
G = tuple(tuple(dot(a, b) for b in zip(*Z)) for a in zip(*Z))
assert G == identity(K) and Z == identity(K)
smin2 = min(G[i][i] for i in range(K))
smax2 = max(dot(z, tuple(dot(row, z) for row in G)) for z in Z)
for A in X, Y:
    assert max(abs(v) for row in A for v in row) == max(dot(x,y)**4 for x in zip(*A) for y in zip(*A)) == 1
assert smin2 == smax2 == 1
kappa = 1
C = 512*smax2*K*(K-2+p)/(3*smin2*(1-p))
base = 2*K/delta
L = log(base*T*T)
assert log(base) > 1
print('Theorem 6.1; Assumptions 3.1-3.3; (11); Lemma C.3 pp. 20, 25')
print('T = 10^14, gap', gap, 'delta', float(delta), 'log factor', base, 'Ce', C)
# (3)-(6): constant diagonal makes stopping independent of candidates.
coupling = [[p if i == j else (1-p)/(K-1) for j in range(K)] for i in range(K)]
assert all(sum(row) == 1 and row[i] == p for i, row in enumerate(coupling))
assert F(2, K-1) == 1  # integral bound for the nonforced count
failure_den = 6*base
failure = pi**2/failure_den
success = 1-6*delta
assert failure < 0.003 < success
print('union denominator', failure_den, 'event >', 1-0.003, 'required', float(success))
# min(t, C L_t + 1) <= sqrt((C+1)t L_t), L_t > 1
print('minimum bound coefficient', C+1)
ratio = gap*(sqrt(C+1)+1+sqrt(0.5))/sqrt(2)
assert ratio < 0.04
imputation = 2*sigma*kappa
main = 4*sigma*kappa/p
assert 2*ratio < imputation and 2*ratio/p < main
print('gap N3/B <=', ratio, '< 0.04; penalties per B', imputation, main)
count = min(T, C*L+1) + sqrt(T) + sqrt(T*L/2)
regret = gap*(T-count)
coef = 32*sigma*kappa/p
bound = 2*C*L + coef*sqrt(2*D*T*L/smin2) + sqrt(2*T*log(2/delta)) + 4*sqrt(T) + 2*delta
assert regret > 9.99e10 > bound and regret > 10*bound
print('coefficients', 2*C, coef, 2*D, 2/delta, float(2*delta))
print('regret >=', regret, '> 9.99 x 10^10; bound', f'{bound/1e9:.4f} x 10^9')
lemma_coef = 8*sigma*kappa/p
lemma = lemma_coef*sqrt(2*D*L/(smin2*T))
error = max(abs(dot(z, theta)) for z in Z)
assert T >= C*L and error > lemma and failure < 1-3*delta
print('lemma coefficient', lemma_coef, 'error', error, 'bound', f'{lemma:.7f}', 'required', float(1-3*delta))
# Repair: M users, X=(1,0,...,0), Y=[1], complement basis e_2,...,e_M; only arm j>=2 has a nonzero mean.
for m in range(3, 8):
    rows = identity(m)  # row 0 is X, the other rows are the basis: the augmented features are unit vectors
    assert all(dot(rows[0], r) == 0 for r in rows[1:])
    for j in range(1, m):
        phi = tuple(dot(r, rows[j]) for r in rows)  # effective parameter for a unit mean of arm j+1
        assert phi[0] == 0 and sum(v != 0 for v in phi[1:]) == 1  # one nonzero row: d_hx = 1
D2 = (1+1)*(1+0)
M2, T2 = 10**8, 10**40
L2 = log(2*M2*T2*T2/delta)
bound2 = 1024*M2*(M2-2+p)/(3*(1-p))*L2 + coef*sqrt(2*D2*T2*L2) + sqrt(2*T2*log(2/delta)) + 4*sqrt(T2) + 2*delta
mean2 = sqrt((M2-1)/T2)
kl = (T2/(M2-1))*mean2**2/2  # at most T/(M-1) expected plays of arm j when all means are zero
prob = exp(-kl)/2 - 2/(M2-1)  # Bretagnolle-Huber, and Markov for the event of T/2 plays
low = sqrt((M2-1)*T2)/2  # regret when arm j is played less than T/2 times
assert mean2 <= 1 and abs(kl-0.5) < 1e-9 and prob > 0.3 > 6*delta and low > 4.99e23 > bound2
print('any algorithm: M = 10^8, T = 10^40, divergence', f'{kl:.3f}', 'probability', f'{prob:.4f}', '> 0.3')
print('regret >', f'{low/1e23:.8f} x 10^23', '> 4.99 x 10^23; bound', f'{bound2/1e23:.2f} x 10^23')
print('OK')
