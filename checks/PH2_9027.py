from random import Random
from sympy import Matrix, Rational, ceiling, diag, eye, zeros

print('Theorem 2.3 (p. 5), Definition 2.1 (p. 3), Appendix C (p. 15)')
C = 3
r = r1 = alpha = lam = 1
N = int(ceiling(C))
m = N + 1
d = 2*m
assert C > 0 and r1 >= r and N >= C*r1 and lam > 0
leaves = [range(m), range(m, d)]
assert list(leaves[0]) + list(leaves[1]) == list(range(d))
assert all(len(leaf) == m for leaf in leaves)

# Treat each floating-point Gaussian draw as an exact dyadic rational.
rng = Random(9027)
B = Matrix(d, N, lambda i, j: Rational(rng.gauss(0, 1)))
G = eye(d)
target = G.inv()
Y = B
assert G*Y == B and target*B == Y
A = B[:m, :]
assert A.rank() <= N < m
q = A.T.nullspace()[0]
v = q.col_join(zeros(m, 1)).normalized()
assert v.dot(v) == 1 and B.T*v == zeros(N, 1)
W = eye(d) + v*v.T

# Definition 2.1: leaf diagonals, leaf bases, and compressed root.
U = V = diag(eye(m)[:, :r1], eye(m)[:, :r1])
assert U.shape == V.shape == (d, 2*r1)
for M in (target, W):
    D = diag(M[:m, :m], M[m:, m:])
    root = U.T*(M-D)*V
    assert root == zeros(2*r, 2*r) and D + U*root*V.T == M
    Z = (M*B).applyfunc(lambda x: x if x >= 0 else alpha*x)
    penalty = Rational(lam, 2)*(alpha-1)**2
    loss = sum(x*x for x in Z-Y) + penalty
    assert penalty == loss == 0
    print('loss:', loss)
assert W*B == target*B and W != target
assert W*v == 2*v and target*v == v
error = (W*v-target*v).norm()
assert error == 1 and error > 0
print(f'C={C}, N={N}, d={d}, unit-input error={error}')
print('OK')
