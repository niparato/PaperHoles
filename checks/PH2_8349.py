from itertools import combinations
from mpmath import mp
from sympy import Matrix, eye, Rational

# Independent standard Gaussian roots and independent standard Gaussian errors.
X = ('X1', 'X2', 'Z')
Y = ('Y1', 'Y2')
beta = Matrix([[1, 0, 1], [0, 1, 1]])
k = len(Y)
parents = {y: {x for j, x in enumerate(X) if beta[i, j] != 0}
           for i, y in enumerate(Y)}
assert parents == {'Y1': {'X1', 'Z'}, 'Y2': {'X2', 'Z'}}
assert all(b == 1 for b in beta if b)
T = eye(len(X) + k)
T[len(X):, :len(X)] = beta
cov = T * T.T
assert cov.is_positive_definite and cov[:3, :3] == eye(3)
A, B = ('X1', 'Z'), ('X2', 'Z')
U, V = set(A + Y), set(B + Y)
assert U & V == {'Z', *Y}


def ancestors(nodes, removed):
    # Only the response nodes have parents, all of them roots.
    left = nodes - removed
    return left | (set().union(*(parents.get(v, set()) for v in left)) - removed)


C, D = {'Y2'}, {'Z', 'Y1'}
assert ancestors(U, C) == {'X1', 'Z', 'Y1'}
assert ancestors(V, D) == {'X2', 'Y2'}
subsets = [set(s) for n in range(len(X + Y) + 1) for s in combinations(X + Y, n)]
minimum = min(len(c) + len(d) for c in subsets for d in subsets
              if ancestors(U, c).isdisjoint(ancestors(V, d)))
assert minimum == len(C) + len(D) == 3
predicted = minimum - k


def block(rows, cols):
    return cov.extract([(X + Y).index(v) for v in rows], [(X + Y).index(v) for v in cols])


H = block(Y, Y)
assert H.det() > 0
M = block(A, B) - block(A, Y) * H.inv() * block(Y, B)
assert M == Matrix([[1, -2], [-2, 4]]) * Rational(1, 8)
assert M.rank() == block(A + Y, B + Y).rank() - k == predicted == 1

# Given Z, the two tests use disjoint pairs of independent inputs.
inputs = [{j for j in range(T.cols) if T[i, j] and j != X.index('Z')}
          for i in range(len(X), T.rows)]
assert inputs[0].isdisjoint(inputs[1])
assert all(T[i, X.index('Z')] == 1 for i in range(len(X), T.rows))
s2 = H[0, 0] - 1
assert s2 == H[1, 1] - 1 == 2
mp.dps = 35
s = mp.sqrt(int(s2))
threshold = 0
assert 0 < mp.ncdf(threshold) < 1


def moment(i, j):
    # Unnormalized g(Z)^i Z^j moment. Cancel powers of the selection probability.
    def integrand(z):
        t = (z - threshold) / s
        return mp.npdf(z) * mp.ncdf(t)**(2-i) * (mp.npdf(t)/s)**i * z**j
    return mp.quad(integrand, [-mp.inf, 0, mp.inf])


p = moment(0, 0)
assert 0 < p < 1
g, z = moment(1, 0)/p, moment(0, 1)/p
u = moment(2, 0)/p - g*g
v = moment(1, 1)/p - g*z
w = moment(0, 2)/p - z*z
det = u*w - v*v
assert u > 0 and w > 0 and det > 0
rank = 2 if det else int(any((u, v, w)))
assert rank > M.rank() and rank - predicted == 1
print('selection probability:', format(float(p), '.5f'))
print('selected block entries:', *(format(float(x), '.8f') for x in (u, v, v, w)))
print('determinant:', format(float(det), '.10f'))
print('minimum:', minimum, 'prediction:', predicted)
print('Step 2 (p. 13): rank(M+K) =', rank, '> rank(M) =', M.rank(), 'M =', M)
print('OK')
