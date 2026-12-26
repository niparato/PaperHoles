from itertools import combinations, product
from collections import deque

V = range(4)
E = {(i, j) for i in V for j in V if j != (i + 1) % 4}
assert all((i, i) in E for i in V)

def ecc(source, removed):
    dist = {source: 0}
    q = deque([source])
    while q:
        i = q.popleft()
        for j in V:
            if j != removed and (i, j) in E and j not in dist:
                dist[j] = dist[i] + 1
                q.append(j)
    assert set(dist) == set(V) - {removed}
    return max(dist.values())

radii = [max(ecc(a, b), ecc(b, a)) for a, b in combinations(V, 2)]
rad = min(radii)
assert radii == [2] * 6 and rad == 2
# The minimum two-source radius for the weaker Theorem 4.7.
rad_two = min(max(min(0 if v == s else 1 if (s, v) in E else 2
                      for s in pair) for v in V)
              for pair in combinations(V, 2))
assert rad_two == 1 and 1 + rad_two == 2
# All failure patterns through the decision time; a later failure is equivalent
# to no failure through that time. Self-delivery is local and need not be sent.
patterns = [(None, None, frozenset())]
for f in V:
    neighbors = {j for j in V if j != f and (f, j) in E}
    for r in (1, 2):
        for bits in product((0, 1), repeat=len(neighbors)):
            sent = frozenset(j for j, bit in zip(sorted(neighbors), bits) if bit)
            patterns.append((f, r, sent))
assert len(patterns) == 33
runs = 0
for x in product(range(3), repeat=4):
    for f, r, sent in patterns:
        def delivered(i, j, round_):
            if (i, j) not in E:
                return False
            if i != f or r is None or round_ < r:
                return True
            if round_ > r:
                return False
            return j != i and j in sent
        h1 = [{i: x[i] for i in V if delivered(i, j, 1)} for j in V]
        alive = [j for j in V if j != f]
        decisions = []
        for j in alive:
            histories = {i: h1[i] for i in V if delivered(i, j, 2)}
            if 3 in histories and 0 not in histories[3]:
                value = histories[3][3]
            else:
                known = [h[0] for h in histories.values() if 0 in h]
                if 0 in h1[j]:
                    known.append(h1[j][0])
                assert known and set(known) == {x[0]}
                value = known[0]
            decisions.append(value)
        assert len(set(decisions)) == 1 and decisions[0] in x
        runs += 1
assert runs == 2673 and 2 < 1 + rad
# Proof of Lemma 4.9 (p. 20). Since floor(t/k) = 1, the source complex holds the states of the
# survivors after one round in which exactly one process crashes; one failure-free round follows.
facets = set()
for x in product(range(2), repeat=4):
    for f, r, sent in patterns:
        if r == 1:
            facets.add(frozenset(
                (j, frozenset((i, x[i]) for i in V if (i, j) in E and (i != f or j in sent)))
                for j in V if j != f))

def names(face):
    return {j for j, state in face}

def image(phi):
    """Equation (5): keep a survivor if it hears no state that contains the crashed process."""
    dirty = {v for v in phi if {i for i, value in v[1]} - names(phi)}
    heard = {j: frozenset(v for v in phi if (v[0], j) in E) for j in names(phi)}
    return {(j, h) for j, h in heard.items() if not h & dirty}

# sigma: the states of 1 and 2 when all inputs are 0 and 2 has not heard 0.
sigma = frozenset({(1, frozenset({(1, 0), (2, 0), (3, 0)})), (2, frozenset({(2, 0), (3, 0)}))})
D = set(V) - names(sigma)
# D' = {d} qualifies if the other member of D does not reach everyone else in one round.
qualifies = [d for d in sorted(D) if ecc(min(D - {d}), d) > 1]
assert D == {0, 3} and qualifies == [3]
# Condition C1 gives a facet with the processes 0, 1, 2, but every facet over sigma has 1, 2, 3.
over = [phi for phi in facets if sigma <= phi]
assert any(names(phi) == {0, 1, 2} for phi in facets)
assert over and all(names(phi) == {1, 2, 3} for phi in over)
# sigma does not determine whether 3 has heard 0.
assert {0 in {i for i, value in dict(phi)[3]} for phi in over} == {True, False}
# Equation (6): the vertices common to the images of all facets over sigma, with names in sigma.
face_image = {v for v in set.intersection(*map(image, over)) if v[0] in names(sigma)}
assert not face_image
print('Theorem 4.10, p. 15; Lemma 4.9, proof on p. 20; Theorem 4.7')
print('33 failure patterns; 2673 executions; six radius maxima:', radii)
print("D:", D, "; D':", qualifies, '; facets over sigma:', len(over), '; image of sigma:', face_image)
print('OK')
