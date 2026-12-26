from collections import Counter
from fractions import Fraction
from itertools import combinations, product


H = {1, 2, 3}
edges = list(combinations(sorted(H), 2))
delta = 3
degree = Counter(v for e in edges for v in e)
assert set(degree.values()) == {2}
pruned = {v for v in H if degree[v] != 1}
assert pruned == H and delta >= len(edges) == 3

# Enumerate all nonempty occurrence intervals on paths of up to delta edges.
def widths():
    for length in range(delta + 1):
        intervals = [set(range(a, b + 1)) for a in range(length + 1)
                     for b in range(a, length + 1)]
        for choice in product(intervals, repeat=len(pruned)):
            occ = dict(zip(sorted(pruned), choice))
            if all(occ[u] & occ[v] for u, v in edges):
                assert set.intersection(*choice)
                yield max(sum(i in s for s in choice) for i in range(length + 1)) - 1


width = min(widths())
assert width == 2 and width >= 1
print('Theorem 2 (p. 5), Theorem 24 (p. 14), Remark 8 (p. 7)')
print('degrees:', degree, 'pruned pathwidth:', width)


def check(n):
    indices = range(1, n + 1)
    target = Counter()
    for values in product(indices, repeat=len(H)):
        f = dict(zip(sorted(H), values))
        target[tuple((e, f[e[0]], f[e[1]]) for e in edges)] += 1

    x, y, z = (1, 2), (2, 3), (1, 3)
    A = {('A', i, j) for i, j in product(indices, repeat=2)}
    B = {('B', i, k) for i, k in product(indices, repeat=2)}
    layers = [{'s'}, A, B, {'t'}]
    graph = {v: {} for layer in layers for v in layer}
    for a in A:
        _, i, j = a
        graph['s'][a] = (x, i, j)
        for b in B:
            _, h, k = b
            if h == i:
                graph[a][b] = (y, j, k)
    for b in B:
        _, i, k = b
        graph[b]['t'] = (z, i, k)

    variables = {(e, i, j) for e in edges for i, j in product(indices, repeat=2)}
    for layer, following in zip(layers, layers[1:]):
        assert all(graph[v] and graph[v].keys() <= following for v in layer)
        assert set().union(*(graph[v].keys() for v in layer)) == following
        assert all(label in variables for v in layer for label in graph[v].values())
    assert not graph['t']

    def paths(v):
        if v == 't':
            yield ()
        for w, label in graph[v].items():
            for rest in paths(w):
                yield tuple(sorted((label,) + rest))

    output = Counter(paths('s'))
    assert {len(m) for m in output} == {delta}
    assert output == target and set(output.values()) == {1}
    size = len(graph)
    edge_count = sum(map(len, graph.values()))
    middle = sum(len(graph[a]) for a in A)
    assert size == 2*n**2 + 2 and edge_count == n**3 + 2*n**2
    assert middle == len(target) == n**(width + 1)
    # Any two factors determine the third, in every choice of positions.
    pairs = Counter(pair for m in target for pair in combinations(m, 2))
    assert set(pairs.values()) == {1}
    ratio = Fraction(size, len(target))
    assert ratio == Fraction(2, n) + Fraction(2, n**3)
    if n >= 3:
        assert size < len(target)
    print(n, size, edge_count, middle, len(target), ratio)
    return ratio


print('n vertices edges middle_edges required_product_gates_at_least ratio')
ratios = [check(n) for n in (1, 2, 3, 4, 8, 16)]
assert all(a > b for a, b in zip(ratios, ratios[1:]))
print('OK')
