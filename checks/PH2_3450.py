from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, floor

print('Theorems 3.1 and 3.2 (p. 5); Definition 2.1 (p. 3); Lemma B.2 (p. 12); Algorithm 1 lines 8-10')
N = (1, 2, 3)
n, B, r = len(N), 3, 5
cost = {'a': 1, 'b': 2, 'c': 3}
u = {i: dict(a=5, b=1, c=1) for i in N}
C = (1, 2, 3)
levels = range(1, r + 1)
f = {l: range(l, r + 1) for l in levels}
beta = delta = 1
gamma = mu = F(3, 4)
assert 0 < gamma <= 1 and 0 < mu <= 1 and beta in levels and delta in levels
assert C == tuple(range(1, B + 1)) and set(C) <= set(cost.values())
assert all(isinstance(x, int) and x > 0 for x in cost.values())
assert {j * B // n for j in N} <= set(C)
assert all(set(range(l, r + 1)) <= set(f[l]) for l in levels)


def subsets(items):
    for k in range(len(items) + 1):
        yield from combinations(items, k)


def disc(i, a):
    return u[i][a]


def support(a, S, l):
    return sum(u[i][a] >= l for i in S)


def gen(S, l, x):
    return 'a'


for i, a in product(N, cost):
    assert u[i][a] in levels and abs(disc(i, a) - u[i][a]) == 0 <= beta
for S, l, x in product(subsets(N), levels, C):
    a = gen(S, l, x)
    assert cost[a] <= x
    assert support(a, S, l) == max(support(t, S, l) for t in cost if cost[t] <= x)
    best = max(support(t, S, l) for t in cost if cost[t] <= ceil(mu*x))
    assert best == len(S)
    assert support(a, S, l-delta) >= gamma * best  # (1), cross-multiplied for empty S

quota = {t: F(x*n, B) for t, x in cost.items()}
print('quotas', tuple(map(str, quota.values())))
assert all(floor(q) == ceil(q) for q in quota.values())
theta = 5
assert theta in levels
feasible = set()
for W in subsets(cost):
    if sum(cost[t] for t in W) > B:
        continue
    for assignment in product(W, repeat=n):
        if not all(assignment.count(t) in (floor(quota[t]), ceil(quota[t])) for t in W):
            continue
        feasible.add(W)
        value = {i: u[i][t] for i, t in zip(N, assignment)}
        S = [i for i in N if value[i] == 1][:2]
        assert len(S) == 2 and all(u[i]['a'] >= theta for i in S)
        for b, d in [(2*beta + delta, 1/(gamma*mu)), (0, 1)]:
            required = d * ceil(quota['a'])
            high = max(value[i] for i in S)
            assert len(S) >= required and high < theta - b
            print(W, assignment, (b, str(d)), f'{len(S)} >= {required}, {high} < {theta}-{b} = {theta-b}')
assert feasible == {('c',), ('a', 'b')}

# Trace successful iterations at the initial level and cost cap.
remaining = list(N)
W = set()
removed_for = []
while remaining:
    assert B - sum(cost[t] for t in W) >= C[0]
    candidates = {gen(remaining, l, C[0]) for l in f[r]}
    a, = candidates
    voters = sorted((i for i in remaining if disc(i, a) >= r), key=lambda i: -disc(i, a))
    k = ceil(quota[a])
    assert len(voters) >= k > 0
    for i in voters[:k]:
        remaining.remove(i)
        removed_for.append(a)
    W.add(a)
assert W == {'a'} and removed_for.count('a') > ceil(quota['a'])
print(W, removed_for, removed_for.count('a'), '>', ceil(quota['a']))
assert sum(cost[t] for t in removed_for) == B and all(u[i]['a'] == r for i in N)
assert all(u[i]['a'] >= u[i][t] for i in N for t in cost)
# Theorem 3.2 with separately charged copies, same B, C and accuracy parameters.
N = tuple(range(1, 6))
n, r = len(N), 6
levels = range(1, r + 1)
f = {l: range(l, r + 1) for l in levels}
cost = dict(a=1, b=1, c=1, d=2, e=3)
groups = dict(a={1, 2}, b={3, 4}, c={5})
u = {i: {t: 6 if i in groups.get(t, ()) else 1 for t in cost} for i in N}
assert set(cost.values()) == set(C) and beta in levels and delta in levels
assert all(set(range(l, r + 1)) <= set(f[l]) for l in levels)
assert all(disc(i, t) == u[i][t] in levels for i, t in product(N, cost))


def exact_gen(S, l, x):
    return max((t for t in cost if cost[t] <= x), key=lambda t: support(t, S, l))


for S, l, x in product(subsets(N), levels, C):
    t = exact_gen(S, l, x)
    best = max(support(v, S, l) for v in cost if cost[v] <= ceil(mu*x))
    assert cost[t] <= x and support(t, S, l) >= best
    assert (best > 0) == bool(S)
    assert support(t, S, l-delta) >= gamma * best

quota = {t: F(x*n, B) for t, x in cost.items()}
remaining = set(N)
copies = []
failed = []
for l in reversed(levels):
    for x in C:
        while remaining and B - sum(cost[t] for t in copies) >= x:
            candidates = [exact_gen(remaining, h, x) for h in f[l]]
            t = max(candidates, key=lambda v: support(v, remaining, l))
            voters = sorted((i for i in remaining if disc(i, t) >= l), key=lambda i: -disc(i, t))
            k = ceil(quota[t])
            if len(voters) < k:
                failed.append((l, x, len(voters), k))
                break
            assert (l, x, k) == (6, 1, 2) and set(voters) == groups[t]
            copies.append(t)
            remaining.difference_update(voters[:k])
assert copies == ['a', 'b'] and remaining == {5}
assert B - sum(cost[t] for t in copies) == 1
assert failed == [(l, 1, 1, 2) for l in reversed(levels)]
capacity = sum(ceil(quota[t]) for t in copies)
assert capacity == 4 < n and B // n == 0 and B // n not in C
assert sum(cost[t] for t in groups) == B and set.union(*groups.values()) == set(N)
assert sum(map(len, groups.values())) == n
for t, S in groups.items():
    assert floor(quota[t]) <= len(S) <= ceil(quota[t])
    assert all(u[i][t] == r for i in S)
print(copies, quota['a'], failed, remaining, capacity, '<', n, groups)


# Copies allowed, and q = ceil((c(W)+c(t))n/B) - ceil(c(W)n/B) in lines 8-9; exact queries, C = [B], f(l) = [l, r].
def new_quota_process(u, cost, B, r):
    n, left, W, sizes = len(u), set(u), [], []
    for l in range(r, 0, -1):
        for x in range(1, B + 1):
            while left and B - sum(cost[t] for t in W) >= x:
                def sup(t, h):
                    return sum(u[i][t] >= h for i in left)
                answers = [max((t for t in cost if cost[t] <= x), key=lambda t: sup(t, h)) for h in range(l, r + 1)]
                t = max(answers, key=lambda v: sup(v, l))
                spent = sum(cost[v] for v in W)
                q = ceil(F((spent + cost[t])*n, B)) - ceil(F(spent*n, B))
                assert floor(F(cost[t]*n, B)) <= q <= ceil(F(cost[t]*n, B))
                voters = sorted((i for i in left if u[i][t] >= l), key=lambda i: -u[i][t])
                if len(voters) < q:
                    break
                W.append(t)
                sizes.append(q)
                left -= set(voters[:q])
                assert len(left) == n - ceil(F((spent + cost[t])*n, B))
    return W, sizes, left


first = new_quota_process({i: dict(a=5, b=1, c=1) for i in (1, 2, 3)}, dict(a=1, b=2, c=3), 3, 5)
second = new_quota_process(u, cost, B, r)
assert first == (['a', 'a', 'a'], [1, 1, 1], set())
assert second == (['a', 'b', 'c'], [2, 2, 1], set())
print('new quota:', first[:2], second[:2])
print('OK')
