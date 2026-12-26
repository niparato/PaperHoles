from itertools import product
from graphlib import TopologicalSorter, CycleError
from sympy import Matrix, Rational as Q, eye, sqrt, log, symbols, limit, oo


def dag(edges):
    graph = TopologicalSorter()
    for i, j in edges:
        graph.add(j, i)
    try:
        graph.prepare()
    except CycleError:
        return False
    return True


# Zero-based indices, unit noise variances.
m = 3
chain = {(0, 1), (1, 2)}
allowed = chain | {(j, i) for i, j in chain}
order = (0, 2, 1)
C = 100
assert dag(chain) and chain <= allowed and sorted(order) == list(range(m))
assert C > len(allowed) and isinstance(C, int)
B = Matrix(m, m, lambda i, j: int((i, j) in chain))
L = (eye(m) - B.T).inv()
S = L * L.T
assert S.is_positive_definite and S.det() == 1
print('C =', C, 'covariance', S, 'det', S.det())
n = symbols('n', positive=True)
penalty = log(m)/n
dmax = max(sum(j == k for i, j in allowed) for k in range(m))
rate = sqrt(dmax**2*m**4*log(m)/n)
assert dmax == 2 and penalty.is_positive and limit(penalty, n, oo) == 0
assert limit(n/log(n), n, oo) == oo and limit(rate, n, oo) == 0

# Enumerate all orientations and omissions of the two links, fitting (6).
fits = {}
for a, b in product([None, (0, 1), (1, 0)], [None, (1, 2), (2, 1)]):
    E = frozenset((a, b)) - {None}
    assert E <= allowed and dag(E)
    G = eye(m)
    residuals = []
    for j in range(m):
        parents = sorted(i for i, k in E if k == j)
        if parents:
            beta = S.extract(parents, parents).inv() * S.extract(parents, [j])
            for i, x in zip(parents, beta):
                assert abs(x) <= 1
                G[i, j] = -x
        r = G[:, j].dot(S * G[:, j])
        assert Q(1, 2) <= r <= 3
        residuals.append(r)
        G[:, j] = G[:, j]/sqrt(r)
    assert sum(x != 0 for x in G) <= 5 and max(map(abs, G)) <= sqrt(2)
    assert G.norm() <= sqrt(10) < 4
    assert G.det() >= 1/(3*sqrt(3))
    assert G.det()/G.norm()**2 > Q(1, 60)
    fits[E] = G, residuals
assert len(fits) == 9
print(len(fits), 'fits: norm <= sqrt(10), singular values in [1/60,4]')

# Algorithm 1, column 2 before its diagonal update. Other diagonals
# affect only their own columns. Test the limiting (zero penalty) gains.
g = eye(m)[:, 1]
edges = set()
gains = []
for i in order:
    if i == 1:
        break
    assert (i, 1) in allowed and dag(edges | {(i, 1)})
    old = g.dot(S*g)
    g[i] -= (S*g)[i]/S[i, i]
    gains.append(old - g.dot(S*g))
    edges.add((i, 1))
assert gains == [1, Q(1, 3)] and min(gains) > 0
assert g == Matrix([-1, 1, -Q(1, 3)])
assert all(not dag(edges | {e}) for e in allowed - edges)
print('column', g.T, 'gains', *gains)
g[1] = Q(5, 4)
q = g.dot(S*g)
best = min(rs[1] for E, (_, rs) in fits.items() if not edges <= E)
assert best == S[1, 1] - S[2, 1]**2/S[2, 2] == Q(2, 3)
assert q == Q(23, 24) < 1 and best*g[1]**2 > 1
print('trial d, quadratic, best reduced variance:', g[1], q, best)

bad, rb = fits[frozenset(edges)]
true, rt = fits[frozenset(chain)]
assert [-bad[i, 1]/bad[1, 1] for i in (0, 2)] == [Q(1, 2)]*2
assert rb == [1, Q(1, 2), 3] and rt == [1, 1, 1]


def score(G):
    return (G.T*S*G).trace() - 2*log(G.det())


opt = m + log(S.det())
assert score(true) == opt == 3
gap = (score(bad) - opt).simplify()
assert gap == log(Q(3, 2)) and gap > limit(rate, n, oo)
print('residuals', rb, rt, 'optimal limit', opt, 'gap', gap)
# Setting II.2, u=1 and v=3 in the paper.
for e in [(2, 0), (0, 2)]:
    assert e not in allowed and dag(edges | {e})
A = 2*sum(S[2, k]*bad[k, 0] for k in range(m) if k != 2)
lhs = limit(4*S[2, 2]*penalty, n, oo)
assert lhs == 0 < A**2 == 4 and A == 2
print('p. 13: 4 Sigma_33 lambda^2 ->', lhs, 'Gamma_11 =', bad[0, 0],
      'Sigma_31 =', S[2, 0], 'A_31 =', A, 'square =', A**2)
print('OK')
