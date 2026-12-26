from fractions import Fraction as F
from math import prod


eps = F(1, 100)
w = {1: F(3, 4), 2: F(1, 4)}
success = {1: F(9, 10), 2: F(1, 10)}
group = {1: F(1, 2), 2: F(1, 2)}
features = (0, 1)
assert len(w) == len(set(success.values())) == 2
assert sum(w.values()) == sum(group.values()) == 1
assert min(w.values()) > 0 and min(group.values()) > 0
joint = {(a, x, k): group[a] * w[k] * (success[k] if x else 1-success[k])
         for a in group for x in features for k in w}
assert sum(joint.values()) == 1 and min(joint.values()) > 0
assert all(abs(a) <= 2 and abs(x) <= 1 for a, x, k in joint)
px = {x: sum(joint[a, x, k] for a in group for k in w) for x in features}
post = {(x, k): sum(joint[a, x, k] for a in group)/px[x]
        for x in features for k in w}
q = {x: post[x, 1] for x in features}
assert q[0] < F(1, 2) < q[1]
mode = {x: max(w, key=lambda k: post[x, k]) for x in features}
mean = {k: sum(px[x]*post[x, k] for x in features) for k in w}
hard = {k: sum(px[x] for x in features if mode[x] == k) for k in w}
assert mean == w and min(hard.values()) > 0
# Exact KL zero tests: all probability ratios equal one.
assert all(joint[a, x, k] == group[a]*px[x]*post[x, k] for a, x, k in joint)
var_bound = F(1, 4)
for a in group:
    for k in w:
        cell = sum(joint[a, x, k] for x in features)
        drawn = sum(joint[a, x, j]*post[x, k] for x in features for j in w)
        modal = sum(joint[a, x, j] for x in features for j in w if mode[x] == k)
        assert drawn == cell == group[a]*w[k] > 0
        assert modal == group[a]*hard[k] > 0
        for x in features:
            for p in (post[x, k], 0):  # label or cell indicator, given data
                assert p*(1-p) <= var_bound
assert eps > 0
gap = mean[1]-hard[1]
assert 0 < gap <= abs(mean[1]-hard[2])
print('Assumptions (p. 12):', eps, *w.values(), *success.values(), *group.values())
print('X masses, conditional scores:', px[1], px[0], q[1], q[0])
print('projection, MAP, gap, variance coefficient:', mean[1], hard[1], gap, var_bound)

# Two assignments of equal counts, before restriction.
def scores(z):
    count_only = prod(w[k]**z.count(k) for k in w)
    posterior = prod(post[x, k] for x, k in zip((1, 0), z))
    return count_only, posterior


ratios = [u/v for u, v in zip(scores((1, 2)), scores((2, 1)))]
assert ratios[0] == 1 < ratios[1]
print('Odds in (8.2) (p. 13) vs product posterior:', *ratios)
print('After (8.5) (p. 14), first marginals:', hard[1], mean[1])

# Mode of the count-only posterior in (8.2), weights 3/4 and 1/4: moving one
# observation to cluster 1 multiplies it by w[1]/w[2] > 1, for every sample size.
assert w[1]/w[2] > 1
n = 40
top = max(range(n+1), key=lambda m: w[1]**m * w[2]**(n-m))
assert top == n
# The constant label 1 is exactly fair: its table with A is the product of its margins.
table = {(a, k): group[a]*(k == 1) for a in group for k in w}
label = {k: sum(table[a, k] for a in group) for k in w}
assert all(table[a, k] == group[a]*label[k] for a, k in table)
assert F(top, n) == label[1] != mean[1]
print('Count-only mode, cluster proportions:', label[1], label[2], 'versus', mean[1], mean[2])
print('OK')
