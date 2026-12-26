from itertools import combinations
from math import prod
from sympy import Poly, symbols

alpha = (3, 2)
n, s = sum(alpha), len(alpha)
assert all(a > 0 for a in alpha) and s % 2 == 0
vertices = set(range(1, n + 2))
fence = set()
v = 1
for k, length in enumerate(alpha):
    for _ in range(length):
        fence.add((v, v + 1) if k % 2 == 0 else (v + 1, v))
        v += 1
notch = (n + 1, n - alpha[-1])
edges = fence | {notch}
assert edges == {(1, 2), (2, 3), (3, 4), (5, 4), (6, 5), (6, 3)}
assert (1, alpha[0] + 2) not in edges
print('Theorem 11 (p. 17), Definitions 17, 18 (p. 9), Definition 19 (p. 12)')
print(alpha, n, s, notch, sorted(edges))


def ranks(points, covers):
    assert all({a, b} <= points for a, b in covers)
    order = covers.copy()
    for x in points:
        order |= {(a, b) for a, y in order for z, b in order if y == x == z}
    assert all(a != b for a, b in order)
    assert not any((a, x) in order and (x, b) in order
                   for a, b in covers for x in points)
    return [list(I for I in combinations(sorted(points), k)
                 if all(b not in I or a in I for a, b in covers))
            for k in range(len(points) + 1)]


ideals = ranks(vertices, edges)
r = list(map(len, ideals))
print(ideals, r)
assert r == [1, 2, 3, 2, 2, 1, 1]
assert all(r[j] <= r[j+1] if j < 2 else r[j] >= r[j+1] for j in range(n+1))
i = (n - 1) // 2
assert i == 2 and r[i] - r[n-i] == 1
print('Ineq A:', i, r[i], '>', r[n-i], 'by', r[i] - r[n-i])

# In Lemma 4 vertex 0 is the new bottom vertex.
t = list(map(len, ranks(vertices | {0}, fence | {(0, 1), (0, n+1)})))
u = [a - b for a, b in zip(t, [0] + r, strict=True)]
print('Lemma 4 (pp. 15-16), Lemma 5 (p. 16):', t, u)
assert u == [1, 0, 0, 0, 1, 0, 0, 0]
a, b = i+1, n+1-i
assert t[a] == t[b] and u[a] < u[b]
assert t[a] - u[a] == r[i] > r[n-i] == t[b] - u[b]
print(f'({a},{b}): {u[a]} < {u[b]}; (3): {t[a]}-{u[a]} > {t[b]}-{u[b]}')

# Definition 19: both notches. The old outer edges become transitive.
alpha = (1, 1, 1, 1)
n = sum(alpha)
assert alpha[0] > 0 and len(alpha) % 2 == 0
notches = {(1, alpha[0]+2), (n+1, n-alpha[-1])}
fence = {(j, j+1) if j % 2 else (j+1, j) for j in range(1, n+1)}
assert all(a == 1 for a in alpha)
assert notches == {(1, 3), (5, 3)}
assert fence == {(1, 2), (3, 2), (3, 4), (5, 4)}
points = set(range(1, n+2))
ideals = ranks(points, notches | {(3, 2), (3, 4)})
assert all(b not in I or a in I for level in ideals for I in level for a, b in fence)
d = list(map(len, ideals))
assert d == [1, 2, 1, 1, 2, 1] and d[1] > d[2] == d[3] < d[4]
print('Theorem 12 (p. 22):', alpha, notches, d)

# Clockwise triangles; b_ij is positive for clockwise succession.
arcs = ['P1', 'P5', 'P6', '13', '14', '15']
faces = ['123', '134', '145', 'P15', 'P56', 'P61']
boundary = ['12', '23', '34', '45', '56', '61']
sides = []
B = [[0]*6 for _ in range(6)]
for face in faces:
    assert len(set(face)) == 3
    cycle = [a+b for a,b in zip(face, face[1:]+face[:1])]
    sides.extend(cycle)
    labels = [e if e in arcs else e[::-1] for e in cycle]
    for a,b in zip(labels, labels[1:]+labels[:1]):
        if a in arcs and b in arcs:
            j,k = arcs.index(a), arcs.index(b)
            B[j][k] += 1
            B[k][j] -= 1
assert sorted(sides) == sorted(boundary + arcs + [e[::-1] for e in arcs])
B += [[int(j == k) for j in range(6)] for k in range(6)]
q = symbols('q')
X = [1]*6 + [q]*6
print('Proposition 2 (p. 11), Theorem 13 (p. 22):', arcs, faces)
for index in (3, 1, 2, 4, 5, 6):
    k = index - 1
    assert X[k] == 1
    terms = [prod(x**max(sign*row[k], 0) for x,row in zip(X,B,strict=True))
             for sign in (1, -1)]
    X[k] = sum(terms).expand()
    print(index, terms, X[k])
    B = [[-v if k in (a,b) else v + max(row[k],0)*max(B[k][b],0)
          - max(-row[k],0)*max(-B[k][b],0) for b,v in enumerate(row)]
         for a,row in enumerate(B)]
A = 1+q+q**2
assert X[:5] == [A, A, 1+q, 1+q, A]
assert terms == [q**2*A**2, A]
f = Poly(X[5], q).all_coeffs()[::-1]
n = len(f)-2
assert f == r[::-1] and n == 5 and i == (n-1)//2
assert f[n+1-i] - f[i+1] == 1
print(f, 'Ineq A:', f[n+1-i], '>', f[i+1])
print('OK')
