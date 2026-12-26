from fractions import Fraction as F
from itertools import permutations, product

V = range(4)
E = [(0, 1), (0, 2), (1, 2), (0, 3)]
colors = ['R', 'R', 'R', 'B']
X = set(colors)
w = {('R', 'R'): F(1), ('R', 'B'): F(3),
     ('B', 'R'): F(3), ('B', 'B'): F(4)}
eps = F(1, 2)
f = {'R': F(0), 'B': eps}
g = {'R': eps, 'B': F(0)}
h = {c: (f[c] + g[c]) / 2 for c in X}
assert len(set(E)) == len(E) and all(a != b for a, b in E)
assert set(w) == set(product(X, repeat=2))
assert all(w[a, b] > 0 and w[a, b] == w[b, a] for a, b in w)
assert set(f) == set(g) == X
gamma = [min(w[colors[v], colors[u]] for a, b in E
             for u in ([b] if a == v else [a] if b == v else [])) for v in V]
assert gamma == [1, 1, 1, 3]

def diagram(values, order, tie):
    parent = list(V)
    representative = list(V)
    tuples, deaths, cycles = [], [], []
    def root(v):
        while parent[v] != v:
            v = parent[v]
        return v
    for a, b in order:
        t = w[colors[a], colors[b]]
        ra, rb = root(a), root(b)
        if ra == rb:
            cycles.append((F(1), t, F(0), F(0)))
            continue
        x, y = representative[ra], representative[rb]
        kx = (values[colors[x]], -gamma[x])
        ky = (values[colors[y]], -gamma[y])
        loser = (x if tie == 0 else y) if kx == ky else (x if kx > ky else y)
        winner = y if loser == x else x
        tuples.append((F(0), t, values[colors[loser]], gamma[loser]))
        deaths.append((loser, (a, b)))
        parent[rb] = ra
        representative[ra] = winner
    roots = [v for v in V if root(v) == v]
    for r in roots:
        v = representative[r]
        tuples.append((F(0), None, values[colors[v]], gamma[v]))
    return tuples, cycles, deaths

def cost(a, b):
    if (a[1] is None) != (b[1] is None):
        return float('inf')
    death = 0 if a[1] is None else abs(a[1] - b[1])
    return max(abs(a[0] - b[0]), death) + abs(a[2] - b[2]) + abs(a[3] - b[3])

def bottleneck(a, b):
    return min(max((cost(x, y) for x, y in zip(a, p)), default=0) for p in permutations(b))

for tri in permutations(E[:3]):
    order = list(tri) + [E[3]]
    for tf, tg, th in product(range(2), repeat=3):
        df, cf, pf = diagram(f, order, tf)
        dg, cg, pg = diagram(g, order, tg)
        dh, ch, ph = diagram(h, order, th)
        assert gamma[pf[-1][0]] == 3 and gamma[ph[-1][0]] == 1
        assert df[-1] == (0, None, 0, 1) and dg[-1] == (0, None, 0, 3)
        assert sorted(df[:-1]) == sorted([(0, 1, 0, 1), (0, 1, 0, 1), (0, 3, eps, 3)])
        assert sorted(dg[:-1]) == sorted([(0, 1, eps, 1), (0, 1, eps, 1), (0, 3, eps, 1)])
        assert bottleneck(df, dg) == 2 and bottleneck(cf, cg) == 0
        assert cf == cg == ch == [(1, 1, 0, 0)]
edge_norm = max(abs(w[x] - w[x]) for x in w)
vertex_norm = max(abs(f[x] - g[x]) for x in X)
lhs = bottleneck(df, dg) + bottleneck(cf, cg)
rhs = 3 * edge_norm + vertex_norm
assert lhs > rhs and lhs - rhs == F(3, 2)
print('edges:', ' '.join(f'{a}{b}' for a, b in E), 'gap =', lhs - rhs)
print('epsilon =', eps, 'gamma =', gamma)
print('f diagram =', df, 'g diagram =', dg, 'cycle =', cf)
print('edge norm =', edge_norm, 'vertex norm =', vertex_norm, 'distance =', lhs, 'bound =', rhs)
print('midpoint values =', h, 'last deaths f/midpoint =', pf[-1], ph[-1])
print('OK')
