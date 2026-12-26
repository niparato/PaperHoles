from fractions import Fraction as F
from itertools import product


V = list(product(range(3), range(2), range(2)))

def adjacent(u, v):
    r, p, j = u
    s, q, h = v
    return u != v and (r == s or (p, j) == (q, h) or
                       (j == h and p != q and (s-r) % 3 == 1+p))


A = [[int(adjacent(u, v)) for v in V] for u in V]
I = range(len(V))
d = list(map(sum, A))
m = sum(d) // 2
assert len(V) == 12 and m == 36 and set(d) == {6}
assert all(not A[i][i] and all(A[i][j] == A[j][i] for j in I) for i in I)


def components(M):
    unseen = set(I)
    while unseen:
        todo = [unseen.pop()]
        block = set(todo)
        while todo:
            i = todo.pop()
            for j in I:
                if M[i][j] and j in unseen:
                    unseen.remove(j)
                    block.add(j)
                    todo.append(j)
        yield block


assert list(components(A)) == [set(I)]
y = [r for r, p, j in V]
c = len(set(y))
assert c == 3 and all(y.count(r) == 4 for r in range(c))
prob = [[F(2, 3) if a == p else F(1, 6) for a in range(c)] for r, p, j in V]
assert all(sum(row) == 1 and min(row) > 0 for row in prob)
pred = [row.index(max(row)) for row in prob]
assert pred == [p for r, p, j in V]
val = [i for i in I if V[i][2] == 0]
accuracy = F(sum(pred[i] == y[i] for i in val), len(val))
assert accuracy == F(sum(pred[i] == y[i] for i in I), len(V)) == F(1, 3)
e = 1 - accuracy**2 - (1-accuracy)**2 / (c-1)
b = [sum(x*x for x in row) for row in prob]
Z = [1-x-e for x in b]
for i in I:
    neighbors = [j for j in I if A[i][j]]
    true = {j for j in neighbors if y[j] == y[i]}
    predicted = {j for j in neighbors if pred[j] == pred[i]}
    assert len(true) == len(predicted) == 3 and len(true ^ predicted) == 4
    assert b[i] == F(len(true), d[i]) == F(1, 2)
    assert e == F(len(true ^ predicted), d[i]) == F(2, 3)
    assert Z[i] == F(-1, 6) < 0

T = [[F(A[i][j], d[i]) * (1 if pred[i] == pred[j] else -1) for j in I] for i in I]
B = [[0 if x < 0 and Z[i] < 0 else x for x in T[i]] for i in I]
blocks = list(components(B))
assert sorted(blocks, key=min) == [{i for i in I if pred[i] == p} for p in range(2)]
assert all(B[i][j] == B[j][i] >= 0 for i in I for j in I)
assert all(sum(x > 0 for x in row) == 3 and sum(row) <= 1 for row in B)


def apply(M, v):
    return [sum(x*y for x, y in zip(row, v)) for row in M]


def radius(M, v):
    # A matching eigenvalue certifies the infinity norm bound is sharp.
    bound = max(sum(map(abs, row)) for row in M)
    assert any(v) and apply(M, v) == [bound*x for x in v]
    return bound


signed = radius(T, [(-1)**p for p in pred])
rho = radius(B, [1]*len(V))
assert rho == F(1, 2) < signed == 1
unit_count = 0 if rho < 1 else None
assert unit_count < len(blocks) == 2
for block in blocks:
    v = [int(i in block) for i in I]
    assert apply(B, v) == [rho*x for x in v] != v
    normalized = [[x/sum(row) for x in row] for row in B]
    assert apply(normalized, v) == v

print('Theorem 16, Corollary 15, equations (22), (26), (33), (36)')
print('vertices, edges, degree:', len(V), m, d[0])
print('same true, same predicted, disagreements:', len(true), len(predicted), len(true ^ predicted))
print('probabilities, accuracy, b, e, Z:', *prob[0], accuracy, b[0], e, Z[0])
print('signed and calibrated radii, gap from unity:', signed, rho, 1-rho)
print('unit eigenvalues: claimed, actual:', len(blocks), unit_count)
print('OK')
