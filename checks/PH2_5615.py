from fractions import Fraction
from itertools import combinations
from math import gcd


def det(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**j * a * det([r[:j] + r[j+1:] for r in rows[1:]])
               for j, a in enumerate(rows[0]))


def dist2(x, y):
    return sum((a-b)**2 for a, b in zip(x, y, strict=True))


A, B, C, u, v, w = X = ((2, 0, 0), (0, 2, 0), (-2, -2, 0),
                       (0, 0, 4), (1, 2, 17), (2, -1, 19))
Q = {A, B, C}
k1, k2 = 3, 5
O = (0, 0, 0)
print('Theorem 3.2 Case 2 (p. 4), Theorem 3.1; X =', X)
assert len(set(X)) == len(X) == 6 and all(len(x) == 3 for x in X)
assert Q <= set(X) and len(Q) == k1 < k2 <= len(X) and k2-k1 == 2
norm = {x: dist2(x, O) for x in X}
print('Squared norms:', *norm.values())
for n, expected in [(4, 20), (5, 6928)]:
    rows = [(1, *x) + ((norm[x],) if n == 5 else ()) for x in X]
    minimum = min(abs(det(s)) for s in combinations(rows, n))
    print(n, 'row minimum absolute determinant:', minimum)
    assert minimum == expected > 0
for r, target, k in [(3, Q, k1), (18, set(X)-{w}, k2)]:
    inside = {x for x in X if norm[x] < r*r}
    assert r*r not in norm.values() and inside == target and len(inside) == k
    print('Radius', r, 'inside:', inside)

# Cramer's rule, replacing one affine row at a time.
supports = []
for p in (v, w):
    points = [A, B, C, p]
    rows = [(1, *x) for x in points]
    d = det(rows)
    nums = [det(rows[:i] + [(1, *u)] + rows[i+1:]) for i in range(4)]
    g = gcd(d, *nums)
    d //= g
    nums = [a//g for a in nums]
    print(d, 'u: coefficients', *nums, 'for', points)
    assert min(nums) > 0 and sum(nums) == d
    assert all(sum(a*x[j] for a, x in zip(nums, points)) == d*u[j] for j in range(3))
    assert sum(a*dist2(x, u) for a, x in zip(nums, points)) > 0
    supports.append(set(points))

# Each support in the closed ball forces u into its open interior.
candidates = list(map(set, combinations(X, k2)))
remaining = []
for T in candidates:
    assert T & {v, w}
    forced = {u} if any(s <= Q | T for s in supports) else set()
    if forced <= Q & T:
        remaining.append(T)
print('Candidates:', len(candidates), 'not excluded:', len(remaining))
assert len(candidates) == 6 and not remaining

print('Theorem A.2, Subcase 2.2 (pp. 12-13)')
v1 = min(set(X)-Q, key=norm.get)
assert v1 == u and v1[:2] == (0, 0)
r1 = v1[2]
assert r1 > 3 and all(norm[x] > r1**2 for x in set(X)-Q-{v1})
print('First radius:', r1)
radii = {}
for p in (v, w):
    t = Fraction(norm[p]-norm[v1], 2*(p[2]-v1[2]))
    center = (0, 0, t)
    r = abs(t-r1)
    assert dist2(p, center) == dist2(v1, center) == r*r
    print(p, 'height', t, 'radius', r)
    radii[p] = r
v2 = min(radii, key=radii.get)
assert v2 == v and radii[v] < radii[w]
r2 = radii[v2]
c2 = (0, 0, r1+r2)
south = (0, 0, -r1)
distance = abs(c2[2]-south[2])
print('South pole distance:', distance, 'second radius:', r2)
assert dist2(v2, c2) == r2**2 and r2 >= r1
assert dist2(south, O) == r1**2 and dist2(south, c2) == distance**2 > r2**2
print('OK')
