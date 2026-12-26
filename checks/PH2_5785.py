from collections import Counter, deque
from math import prod

n = 14
V = range(n)
adj = {i: {(i - 1) % n, (i + 1) % n} for i in V}
assert all(len(adj[i]) == 2 and i not in adj[i] for i in V)
assert all(j in V and i in adj[j] for i in V for j in adj[i])
P, Q = (0, 4), (0, 5)
links = P, Q
m1, l1 = 2, 1
m2, l2 = 1, 3
assert m1 > m2 and l2 >= l1 + m1 - m2 and l2 >= l1
assert m1 + l1 < m2 + l2
print('Theorem 3.2(2), Definition 3.1, proof p. 23:', m1 + l1, '<', m2 + l2)


def distances(source):
    d = {source: 0}
    queue = deque([source])
    while queue:
        i = queue.popleft()
        for j in adj[i]:
            if j not in d:
                d[j] = d[i] + 1
                queue.append(j)
    assert len(d) == n
    return d


d = [distances(i) for i in V]
lengths = [d[u][v] for u, v in links]
assert lengths == [4, 5] and all(v not in adj[u] for u, v in links)
print('cycle', len(adj), 'endpoint distances', lengths)


def ball(i, m):
    return {j for j in V if d[i][j] <= m}


def region(pair, m):
    u, v = pair
    return ball(u, m) | ball(v, m)


assert all(len(ball(i, m1)) == 5 for pair in links for i in pair)
intersections = [ball(u, m1) & ball(v, m1) for u, v in links]
assert intersections == [{2}, set()]
print('radius', m1, 'ball size', len(ball(0, m1)), 'intersections', intersections)

# Intern 1-WL signatures within each round. A single signature forces
# equality for every shared update, independently of its parameters.
features = [(1,) for i in V]
rounds = [features]
for t in range(max(l1, l2)):
    x = rounds[-1]
    signatures = [(x[i], tuple(sorted(x[j] for j in adj[i]))) for i in V]
    assert len(set(signatures)) == 1
    codes = {s: k for k, s in enumerate(sorted(set(signatures)))}
    rounds.append([(codes[s], 1) for s in signatures])


def vector_sum(vectors):
    return tuple(map(sum, zip(*vectors)))


def output(pair, m, depth):
    x = rounds[depth]
    return vector_sum(x[i] for i in pair) + vector_sum(x[i] for i in region(pair, m))


for radius, depth in [(m1, l1), (m2, l1), (m2, l2)]:
    bags = [Counter(rounds[depth][i] for i in region(pair, radius)) for pair in links]
    print('radius, depth', radius, depth, 'multisets', bags)
    assert (bags[0] != bags[1]) == (radius == m1)
    assert [b.total() for b in bags] == ([9, 10] if radius == m1 else [6, 6])

large = [output(pair, m1, l1) for pair in links]
small = [output(pair, m2, l2) for pair in links]
assert [x[-1] for x in large] == [9, 10] and large[0] != large[1]
assert small[0] == small[1]
print('M1', large, 'M2', small)

# Exact distance coordinate and NCN (4).
assert l2 >= m1 - 1
counts = [sum(d[u][i] == d[v][i] == m1 for i in V) for u, v in links]
common = [adj[u] & adj[v] for u, v in links]
assert counts == [1, 0] and not any(common)
x = rounds[l2]
ncn = [tuple(prod(x[i][k] for i in pair) for k in range(len(x[0]))) +
       tuple(sum(x[i][k] for i in neighbors) for k in range(len(x[0])))
       for pair, neighbors in zip(links, common)]
assert ncn[0] == ncn[1]
assert small[0] + (counts[0],) != small[1] + (counts[1],)
print('Theorem 3.3(4), proof p. 24: exact counts', counts, 'NCN', ncn)
print('OK')
