from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod

N, delta, beta = 6, F(1, 10), F(9, 10)
lo, hi = F(1, 10), F(9, 10)
modes = [(hi, lo), (lo, hi), (hi, hi)]
weights = [F(2, 5), F(2, 5), F(1, 5)]
assert N > 0 and 0 < delta < 1 and 0 < beta < 1
assert sum(weights) == 1 and min(weights) > 0
assert all(lo <= x <= hi for u in modes for x in u)
print('V endpoints, weights, N, delta, beta:', lo, hi, *weights, N, delta, beta)

# States 0,1,2,d,e. Stop at d since it loops forever.
def paths(u):
    rows = {0: {s: F(1, 3) for s in (1, 2, 'd')}, 'd': {'d': F(1)}, 'e': {}}
    for i, p in enumerate(u, 1):
        rows[i] = {'e': p, 'd': 1-p}
    for s, row in rows.items():
        assert sum(row.values()) == (s != 'e') and all(0 < x <= 1 for x in row.values())
    def walk(path, mass):
        if path[-1] in ('d', 'e'):
            yield path, mass
        else:
            for s, p in rows[path[-1]].items():
                yield from walk(path + (s,), mass*p)
    out = dict(walk((0,), F(1)))
    assert sum(out.values()) == 1 and set().union(*out) == set(rows)
    return out

# Affine rows: the vertices suffice for the entire box.
for vertex in product((lo, hi), repeat=2):
    paths(vertex)

def subsets(items):
    return [frozenset(c) for k in range(len(items)+1) for c in combinations(items, k)]

sets = subsets([0, 1, 2, 'd'])
X, Y = frozenset([1]), frozenset([2])
Z = X | Y
spr, recall, terminal = [], [], []
for u, expected in zip(modes, (X, Y, Z)):
    law = paths(u)
    ends = {r for r in law if r[-1] == 'e'}
    terminal.append(ends)
    base = sum(law[r] for r in ends)
    assert base == sum(u)/3 > 0
    valid, scores = set(), {}
    for c in sets:
        first = {s: {r for r in law if next((x for x in r if x in c), None) == s} for s in c}
        minimal = all(first.values())
        if c <= Z:
            assert minimal
        if minimal and all(sum(law[r] for r in hit & ends) > base*sum(law[r] for r in hit)
                           for hit in first.values()):
            valid.add(c)
        scores[c] = sum(law[r] for r in ends if c.intersection(r))/base
    assert valid == set(subsets(expected))
    assert scores[X] == u[0]/sum(u) and scores[Y] == u[1]/sum(u) and scores[Z] == 1
    spr.append(valid)
    recall.append(scores)
    print('mode, terminal probability, recalls:', u, base, scores[X], scores[Y], scores[Z])

# (12)-(14): compare the increasing binomial tail at delta with its target.
def tail(n, t):
    return sum(comb(N,j)*t**j*(1-t)**(N-j) for j in range(n,N+1))

target = (1-beta)/N
passes = [False] + [tail(n,delta) < target for n in range(1,N)] + [delta**N < 1-beta]
assert passes == [n >= 3 for n in range(N+1)]
print('(11), (12)-(14):', tail(3,delta), '<', target, '<', tail(2,delta))

# Group the iid draws by counts, using their exact product probabilities.
prob = {}
for sample in product(range(3), repeat=N):
    counts = tuple(sample.count(i) for i in range(3))
    prob[counts] = prob.get(counts, 0) + prod(weights[i] for i in sample)
assert sum(prob.values()) == 1
failure = F(0)
for counts, mass in sorted(prob.items()):
    a,b,c = counts
    hits = {h: sum(n for n,v in zip(counts,spr) if h in v) for h in sets}
    assert (hits[X], hits[Y], hits[Z]) == (a+c,b+c,c)
    candidates = {h for h in sets if passes[hits[h]]}
    if candidates - {frozenset()} != {X,Y} or not c:
        continue
    assert min(counts) > 0
    union = frozenset().union(*candidates)
    assert union == Z
    # (16): each raising singleton is directly accessible.
    fronts = [frozenset(s for s in union if frozenset([s]) in v) for v in spr]
    assert fronts == [X,Y,Z]
    def covers(h, j):
        return h in spr[j] and all(h.intersection(r) for r in terminal[j] if fronts[j].intersection(r))
    assert all(covers(h,j) == (i == j) for i,h in enumerate(fronts) for j in range(3))
    def m(family):
        return sum(n for j,n in enumerate(counts) if any(covers(h,j) for h in family))
    full = [f for f in subsets(fronts) if m(f) == N]
    assert full == [frozenset([X,Y,Z])]
    output = full[0]
    assert not output <= candidates
    best = max(map(m, subsets(candidates)))
    assert best == N-c < m(output)
    # At t=(1-beta)^(1/N), even the j=N term exceeds the interior target.
    assert 0 < best < N and 1-beta > target
    def R(family):
        return sum(w for w,v,s in zip(weights,spr,recall)
                   if any(s[h] >= max(s[k] for k in candidates & v) for h in family & v))
    reduced = output - {Z}
    assert recall[2][X] == recall[2][Y] == F(1,2)
    assert R(output) == R(reduced) == 1
    print('(16)-(18), (20)-(22), pp. 16-17, (66):', counts, mass, m(output), best, R(output), R(reduced))
    # Repair: the minimal subfamilies of the candidates that cover every draw the candidates cover.
    same = [f for f in subsets(candidates) if m(f) == m(candidates)]
    assert [f for f in same if not any(g < f for g in same)] == [reduced] and m(reduced) == best
    # (68): the drop in recall-optimal probability for every proper subfamily.
    drops = sorted(R(reduced) - R(f) for f in subsets(reduced) if f != reduced)
    assert drops[0] > 0
    print('repair, (10), (17), (68), (69):', m(reduced), *drops)
    failure += mass
assert failure == F(288,625) > 1-beta and 1-failure < beta
print('failure event, success upper bound:', failure, 1-failure)
print('OK')
