from itertools import combinations, product
from sympy import (N, Rational, Symbol, acosh, asinh, cos, cosh, expand, exp, pi, simplify, sin, sinh,
                   symbols)


d, K = 2, 1
assert K > 0 and -Rational(1, K) < 0
c2 = Symbol('c_2', positive=True)


def check_path(n):
    edges = [(i, i + 1) for i in range(n - 1)]
    adj = [set() for _ in range(n)]
    for u, v in edges:
        assert u != v and v not in adj[u]
        adj[u].add(v)
        adj[v].add(u)
    assert max(map(len, adj)) == 2
    ric = []
    for u, v in edges:
        t = len(adj[u] & adj[v])
        assert t == 0
        ric.append(4 - len(adj[u]) - len(adj[v]) + 3*t)
    assert ric == [1] + [0]*(n-3) + [1]
    mean = Rational(sum(ric), len(edges))

    points = [(cosh(j), sinh(j), 0) for j in range(n)]
    ratios = {}
    for i, x in enumerate(points):
        assert len(x) == d + 1 and x[0] > 0
        dist = {i: 0}
        queue = [i]
        for u in queue:
            for v in adj[u]:
                if v not in dist:
                    dist[v] = dist[u] + 1
                    queue.append(v)
        assert len(dist) == n
        for j, y in enumerate(points):
            dot = -x[0]*y[0] + x[1]*y[1] + x[2]*y[2]
            assert expand((dot + cosh(i-j)).rewrite(exp)) == 0
            if i == j:
                assert expand(dot.rewrite(exp)) == -K
            else:
                length = simplify(acosh(cosh(i-j)))  # (5), K = 1
                assert length == dist[j] == abs(i-j)
                ratios[i, j] = Rational(length, dist[j])
    eps = max(max(r, 1/r) - 1 for r in ratios.values())
    assert eps == 0 and all(ratios[e] == 1 for e in edges)
    print(f'P_{n}: Ric = {ric}, mean = {mean}, all-pairs epsilon = {eps}')
    return mean, eps


print('Theorem 4.1 (p. 4); Appendix D.1, Lemma D.1 (p. 23)')
clients = [check_path(n) for n in (4, 7)]
assert [r for r, _ in clients] == [Rational(2, 3), Rational(1, 3)]
lhs = max(e for _, e in clients)
gap = max(abs(a-b) for (a, _), (b, _) in combinations(clients, 2))
rhs = c2*gap/2
assert lhs < rhs and rhs - lhs == c2/6
print(f'(3), Theorem D.5 (22), p. 24: {lhs} < {rhs}')
for mean, eps in clients:
    bound = c2*abs(mean + Rational(d-1, K))
    assert eps < bound
    print(f'Lemma D.4, (23): {eps} < {bound}')


def mean_curvature(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    ric = [4 - len(adj[u]) - len(adj[v]) + 3*len(adj[u] & adj[v]) for u, v in edges]
    return Rational(sum(ric), len(edges))


# Repair, d = 3: corners of a regular tetrahedron with unit edges, any K > 0, c = cosh(1/sqrt(K))
c = Symbol('c', positive=True)
corners = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]  # divided by sqrt(3): unit vectors
s2 = 3*(c - 1)/4  # sinh(r/sqrt(K))**2 for corners at distance r from the origin
for u, v in product(corners, repeat=2):
    minus_dot = 1 + s2 - s2*Rational(sum(p*q for p, q in zip(u, v)), 3)  # -<x,y>_L/K
    assert expand(minus_dot) == (1 if u == v else c)  # by (5): distance 0 or 1
means = [mean_curvature(n, list(combinations(range(n), 2))) for n in (3, 4)]
assert means == [3, 4]
print(f'Repair, d = 3: complete graphs on 3 and 4 vertices, means {means}, epsilon = 0 for every K')

# Repair, d = 2: star, leaves at distance 1 from the center, angle 2h between two leaves, s = 1/sqrt(K)
h, s = symbols('h s', positive=True)
half = asinh(sin(h)*sinh(s))
assert simplify(cosh(s)**2 - sinh(s)**2*cos(2*h) - (1 + 2*sinh(half)**2)) == 0  # law of cosines
for m in (5, 9):
    assert mean_curvature(m + 1, [(0, j) for j in range(1, m + 1)]) == 3 - m
    leaf = [N((2*half/s).subs({h: pi/m, s: 10**k}), 30) for k in range(4)]
    assert leaf == sorted(leaf) and 0 < 2 - leaf[-1] < Rational(1, 100)
    shown = ', '.join(str(N(x, 6)) for x in leaf)
    print(f'Repair, d = 2: star with {m} leaves, mean {3 - m}, closest leaves for K = 1, 1e-2, 1e-4, 1e-6: {shown}')
print('OK')
