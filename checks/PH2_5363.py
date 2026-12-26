from fractions import Fraction as Q
from itertools import combinations

b, R = 3, Q(8, 5)
p = {1: Q(1, 2), 2: Q(1, 2)}
assert isinstance(b, int) and b > 1 and R > 1
assert all(isinstance(x, int) and 1 <= x < b and w > 0 for x, w in p.items())
assert sum(p.values()) == 1


def cost(t, x):
    return x if t > x else b + t - 1


# After moving late purchases to b, x=b represents every x >= b.
days = range(1, b + 1)
g = tuple(sum(w * cost(t, x) for x, w in p.items()) for t in days)
assert g == (3, Q(5, 2), Q(3, 2))
print('Algorithm 2, Appendix D.6 p. 32; D.2 p. 30; Theorem 5.2')
print('b, R, g:', b, R, *g)
# Substitute f(3)=1-a-c. Each row means u*a+v*c <= w.
rows = []
for x in days:
    i, j, k = (cost(t, x) for t in days)
    rows.append((i-k, j-k, R*min(x, b)-k))
    print('cost coefficients (constant, a, c), cap:', k, i-k, j-k, R*min(x, b))
assert rows == [(2, 0, Q(3, 5)), (1, 2, Q(6, 5)), (-2, -1, -Q(1, 5))]
print('robustness bounds:', rows[0][2], rows[1][2], -rows[2][2])
rows += [(-1, 0, 0), (0, -1, 0), (1, 1, 1)]

# A linear minimum on the bounded polygon, or on any support face,
# occurs at an intersection of two independent boundary lines.
vertices = set()
for (u, v, w), (r, s, z) in combinations(rows, 2):
    det = u*s-v*r
    if not det:
        continue
    a, c = Q(w*s-v*z, det), Q(u*z-w*r, det)
    if all(i*a+j*c <= k for i, j, k in rows):
        vertices.add((a, c, 1-a-c))

values = []
for f in vertices:
    assert min(f) >= 0 and sum(f) == 1
    costs = {x: sum(m*cost(t, x) for t, m in zip(days, f)) for x in days}
    assert all(costs[x] <= R*min(x, b) for x in days)
    mean = sum(p[x]*costs[x] for x in p)
    a, c, _ = f
    assert mean == Q(3, 2) + Q(3, 2)*a + c == Q(3, 2) + Q(3, 4)*(2*a+c) + c/4
    level = max(y for y, m in zip(g, f) if m)
    values.append((mean, level, f))

best, _, policy = min(values)
h = min(level for _, level, _ in values)
restricted, _, other = min(row for row in values if row[1] <= h)
assert h == Q(5, 2) and all(level > 2 for _, level, _ in values)
assert policy[:2] == (Q(1, 10), 0) and best == Q(33, 20)
assert other[:2] == (0, Q(1, 5)) and restricted == Q(17, 10)
assert best < 2 < h and restricted - best == Q(1, 20) > 0
print('optimum:', best, *policy)
print('minimum level:', h, 'restricted optimum:', restricted, *other)
print('gap:', restricted-best)
print('OK')
