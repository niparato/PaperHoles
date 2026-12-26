from fractions import Fraction as F
from math import isqrt

k = 10000
B = F(1, isqrt(isqrt(k)))
assert k * B**4 == 1 and B > 0
A = (1 + 3 * B**2) / B
hubs = [(A, 0, 0), (0, A, 0)]
others = [(B, B, j * B / (k + 1)) for j in range(1, k + 1)]
vertices = hubs + others
n = len(vertices)
m = len(hubs) * len(others)  # all cross pairs, undirected
assert len(set(vertices)) == n and n <= m <= 2*n
assert all(0 < degree < n-1 for degree in (k, 2))  # both parts nonempty, diameter two


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


edges = {dot(h, w) for h in hubs for w in others}
assert edges == {A*B} and min(edges) > 1
assert dot(*hubs) == 0
# Positive increasing third coordinates: the last two maximize a distinct pair.
z = [w[2] for w in others]
assert 0 < z[0] and all(x < y for x, y in zip(z, z[1:])) and z[-1] < B
max_nonedge = max(dot(*hubs), dot(*others[-2:]))
assert max_nonedge < 3*B**2 and min(edges) - max_nonedge >= 1
squares = [dot(v, v) for v in vertices]
assert max(squares[2:]) < 3*B**2 < 1
assert min(squares[:2]) + min(squares[2:]) > 2
geom = sum(squares)
assert geom == 2*A**2 + 2*k*B**2 + sum(t*t for t in z)
assert geom == F(222778109, 500050) and geom < n
print('k, vertices, edges:', k, n, m)
print('A, B, edge, nonedge bound:', A, B, A*B, 3*B**2)
print('Proposition 2 (pp. 52-53), self-edges p. 48:', geom, '<', n)
print('largest small squared norm:', max(squares[2:]))

# For group sizes p,q, complete the square in their means a,b:
# p*a^2+q*b^2 = c*(a-b)^2 + (p*a+q*b)^2/(p+q).
p, q = len(hubs), n-1-len(hubs)
c = F(p*q, p+q)
assert c + F(p*p, p+q) == p and c + F(q*q, p+q) == q
assert -2*c + F(2*p*q, p+q) == 0
a, b = F(q, p+q), -F(p, p+q)
assert a-b == 1 and p*a*a + q*b*b == c
assoc = k*c/2  # each free entry contributes at most twice
assert assoc > 9998 and assoc > 4*geom
ratio = F(4737, 1000)
assert assoc/geom > ratio**2
print('row, discounted total:', c, assoc, '> 9998')
print(f'norm ratio > {float(ratio):.3f}')

# Star K_{1,k}: keep one hub, vectors (A,0) and (B, jB/(k+1)).
star = [(A, 0)] + [w[1:] for w in others]
assert dot(star[0], star[1]) == A*B and A*B - dot(*star[-2:]) >= 1
star_geom = sum(dot(v, v) for v in star)
star_assoc = k * F(k-1, k) / 2  # leaf rows: one neighbor, k-1 non-neighbors
assert star_assoc > 4*star_geom
print('star, squared norms:', star_geom, star_assoc)


# Repair: r disjoint edges x_i y_i, both sides without inner edges, |E| <= 4(r-1).
def condition(edge_list, pairs):
    es = {frozenset(e) for e in edge_list}
    xs, ys = {x for x, _ in pairs}, {y for _, y in pairs}
    assert len(xs | ys) == 2*len(pairs) and all(frozenset(e) in es for e in pairs)
    assert not any(e <= xs or e <= ys for e in es)
    return len(es) <= 4*(len(pairs) - 1)


# S >= 2r - S/(r-1) is S >= 2(r-1): equality there, and S + S/(r-1) increases with S.
assert all(2*(r-1) == 2*r - F(2*(r-1), r-1) for r in range(2, 100))
for size in range(6, 80):
    assert condition([(i, (i+1) % size) for i in range(size)],
                     [(2*i, 2*i+1) for i in range(size//2)])
for d in range(2, 10):
    for e in range(2, 15):  # d root-to-leaf paths with e edges; node (i, s) has depth s
        paths = [[(0, 0)] + [(i, s) for s in range(1, e+1)] for i in range(d)]
        pairs = []
        for i, path in enumerate(paths):
            for s in range(0 if e % 2 and i == 0 else 1, e, 2):
                u, v = path[s], path[s+1]
                pairs.append((u, v) if s % 2 == 0 else (v, u))
        assert condition([t for path in paths for t in zip(path, path[1:])], pairs)
print('OK')
