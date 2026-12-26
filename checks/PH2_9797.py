from fractions import Fraction as F
from itertools import combinations, product
from math import exp, inf, log, sqrt

A = B = (0, 1)
E = frozenset(product(A, B))
U = frozenset({(1, 1)})
S = E - U
L = 1
T = tuple(product(A, B))  # fixed table of ordered pairs
xi = 0


def generate(rule, auxiliary):
    return {e: {z: F(1)} for e, z in zip(sorted(E), rule)}


components = generate(T, xi)
sets = [frozenset(c) for k in range(1, len(E)+1) for c in combinations(E, k)]


def mixture(M):
    return {z: sum(components[e].get(z, 0) for e in M) / F(len(M)) for z in E}


def learn(P):
    return tuple(int(not P[z]) for z in T)


def err(P, f):
    return sum(P[z]*loss for z, loss in zip(T, f))


def kl(p, q):
    return sum(w*log(w/q[x]) if q.get(x) else inf for x, w in p.items() if w)


def information_given_fixed_support(f, value):
    # Both marginals are point masses; conditioning on fixed P_S changes neither.
    joint = {(f, value): F(1)}
    independent = {(x, y): px*py for x, px in {f: F(1)}.items()
                   for y, py in {value: F(1)}.items()}
    return kl(joint, independent)


assert S | U == E and not S & U and S and U
assert all(set(p) == {e} and sum(p.values()) == 1 for e, p in components.items())
P = {M: mixture(M) for M in sets}
m_T = lambda distribution: tuple(product(A, B))
m_xi = lambda distribution: 0
assert m_T(P[E]) == T
for M in sets:
    assert sum(P[M].values()) == 1 and all(w >= 0 for w in P[M].values())
    assert {z for z in E if P[M][z]} == M and m_xi(P[M]) == xi
    for f in product((0, 1), repeat=len(E)):
        assert 0 <= err(P[M], f) <= L

inside = [err(P[N], learn(P[M])) for M in sets for N in sets if N <= M]
assert all(r == 0 for r in inside)
tau = max(abs(x-y) for x in inside for y in inside)
fS, fE = learn(P[S]), learn(P[E])
I = information_given_fixed_support(fS, T)
phi = L*sqrt(min(I/2, 1-exp(-I)))
target, support = err(P[U], fS), err(P[S], fS)
gap = abs(target-support)
assert gap > phi + tau and gap == 1 and phi == tau == 0
print('Corollary 5.8 (9), p. 7; Definition 5.1; Assumptions 5.3, 5.5; Section 3.2')
print('target, support, I, phi, tau, excess:', target, support, I, phi, tau, gap-phi-tau)

miss = {z: 1-P[S][z] for z in S}
assert set(miss.values()) == {F(2, 3)}
print('IID gap:', miss[next(iter(S))], 'to the power n')
for n in range(1, 6):
    iid = transfer = F(0)
    for D in product(S, repeat=n):
        empirical = {z: F(D.count(z), n) for z in E}
        f = learn(empirical)
        assert err(empirical, f) == 0 and err(P[U], f) == 1
        iid += err(P[S], f) / len(S)**n
        transfer += (err(P[U], f)-err(P[S], f)) / len(S)**n
    assert iid == sum(P[S][z]*miss[z]**n for z in S) == F(2, 3)**n
    kappa = abs(transfer)/gap
    assert kappa == 1-iid and 1 > iid+kappa*phi+tau
print('Theorem 5.7 (8): finite-sample checks passed')
QE, QS = {fE: F(1)}, {fS: F(1)}
divergence = kl(QE, QS)
conditional = information_given_fixed_support(fS, tuple(P[U][z] for z in T))
assert divergence == inf and conditional == 0
print('(38), p. 17: KL, conditional information:', divergence, conditional)
tv = sum(abs(QE.get(f, 0)-QS.get(f, 0)) for f in QE.keys() | QS.keys()) / 2
assert gap <= L*tv+tau and tv == 1
print('TV:', tv)
print('OK')
