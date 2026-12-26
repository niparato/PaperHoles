from collections import Counter
from itertools import pairwise


def offline(colors, agents):
    quota = {color: c // agents for color, c in Counter(colors).items()}
    remaining = list(range(len(colors)))
    blocks = []
    for _ in range(agents):
        for i in range(len(remaining)):
            block = (remaining + remaining)[i:i + len(colors) // agents]
            if Counter(colors[j] for j in block) == quota:
                break
        else:
            raise AssertionError('no fair block')
        assert block == sorted(block)
        blocks.append(tuple(block))
        for j in block:
            remaining.remove(j)
    assert not remaining
    return blocks


S = 'RRBRBRBB'
k = 4
m = len(S)
counts = Counter(S)
assert counts == {'R': 4, 'B': 4} and all(c % k == 0 for c in counts.values())
intervals = offline(S, k)
assert intervals == [(1, 2), (3, 4), (5, 6), (0, 7)]
owner = [0] * m
level = {}
for agent, block in enumerate(intervals, 1):
    level[agent] = 1
    for a, (left, right) in enumerate(intervals[:agent - 1], 1):
        if block[0] < left and right < block[-1]:
            level[a] += 1
    for j in block:
        owner[j] = agent
assert owner == [4, 1, 1, 2, 2, 3, 3, 4]
for a in level:
    assert Counter(S[j] for j in range(m) if owner[j] == a) == {'R': 1, 'B': 1}
G = {(a, b) for a, b in pairwise(owner) if a != b}
T = {(a, b) for a, b in G if level[a] != level[b] or level[a] == 1}
cuts = sum(a != b for a, b in pairwise(owner))
assert cuts == 4 and cuts <= 2 * (k - 1) == 6
print('cuts, bound:', cuts, 2 * (k - 1))
assert tuple(level.values()) == (2, 2, 2, 1)
assert G == {(1, 2), (2, 3), (3, 4), (4, 1)} and T == {(3, 4), (4, 1)}
print('Proposition 10 (p. 10), Lemma 11 (pp. 10-11), Lemma 12, Theorem 14 (p. 12)')
print(counts, intervals, owner, level)
for graph in G, G - T, T:
    print(*(f'{a}{b}' for a, b in sorted(graph)))


def neighbors(edges, a):
    return {b for edge in edges if a in edge for b in edge if b != a}


def reachable(edges, a):
    seen = {a}
    todo = [a]
    while todo:
        new = neighbors(edges, todo.pop()) - seen
        seen.update(new)
        todo.extend(new)
    return seen


assert reachable(G, 2) == set(level)
assert reachable(T, 2) == {2} and reachable(T, 4) == {1, 3, 4}
assert len(T) == k - 2
for a, b in G - T:
    parents = {w for w in neighbors(G, a) & neighbors(G, b) if level[w] == level[a] - 1}
    assert not parents
    print('common parents', a, b, parents)

src, dst = 3, 5
beads = list(S)
assert beads[src] == 'R' and 0 <= src < dst < m
beads.insert(dst, beads.pop(src))
u, v = owner[src], owner[dst]
assert (u, v) == (2, 3) and (u, v) in G
# Unit source and sink capacities: max flow equals the path indicator.
flows = [int(v in reachable(edges, u)) for edges in (G, T)]
assert flows == [1, 0]
print(''.join(beads), u, v, flows)

# Repair: edges of G on level one, and every other agent with the first later agent that encloses it.
encloser = {}
for a, (left, right) in enumerate(intervals, 1):
    for b, block in enumerate(intervals[a:], a + 1):
        if a not in encloser and block[0] < left and right < block[-1]:
            encloser[a] = b
tree = {(a, b) for a, b in G if level[a] == level[b] == 1} | set(encloser.items())
assert len(tree) == k - 1 and reachable(tree, 1) == set(level)
assert all(level[b] == level[a] - 1 for a, b in encloser.items())
for a, b in G:
    assert (a, b) in tree or (b, a) in tree or encloser[a] == encloser[b]


# For one unit of flow the active agents are those on a shortest path.
def path(edges, start, end):
    routes = [[start]]
    for route in routes:
        if route[-1] == end:
            return route
        routes += [route + [b] for b in neighbors(edges, route[-1]) if b not in route]


best, active = path(G, u, v), path(tree, u, v)
assert best == [2, 3] and active == [2, 4, 3] and len(active) <= 2 * len(best)
print('repaired T:', *(f'{a}{b}' for a, b in sorted(tree)), ' active agents on G and on T:', best, active)
# Rerun the offline algorithm on the beads of the active agents after the move.
after = owner[:]
after.insert(dst, after.pop(src))
after[dst] = v
places = [j for j in range(m) if after[j] in active]
for a, block in zip(active, offline([beads[j] for j in places], len(active))):
    for i in block:
        after[places[i]] = a
for a in level:
    assert Counter(beads[j] for j in range(m) if after[j] == a) == {'R': 1, 'B': 1}
cuts = sum(a != b for a, b in pairwise(after))
assert cuts <= 2 * (k - 1)
print('owners after the rerun:', after, 'cuts, bound:', cuts, 2 * (k - 1))
print('OK')
