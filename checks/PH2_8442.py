from fractions import Fraction as F
from math import exp, isclose, log, prod

k = 16
V0 = set(range(k))
positive = [{(i, j) for j in range(k)} for i in range(k)]
negative = []
V1 = set.union(*positive)
edges = {(i, j) for i in V0 for j in positive[i]}
n = len(V0 | V1)
assert k >= 2 and n == k*(k+1) and V0.isdisjoint(V1)
assert len(positive) == k and not negative
assert all(i in V0 and j in V1 for i, j in edges)
assert all({i for i, v in edges if v == j} == {h} for h in V0 for j in positive[h])
q = p = F(1, k**2)
assert 0 < q < 1 and 0 < p <= F(1, 2)
print('k, n, seed, edge:', k, n, q, p)
a, b, c, d = [-log(v) for v in (q, 1-q, p, 1-p)]
assert a > b and c > d > 0 and a == c == 2*log(k) and b == d
alpha = 1 + log(k)
per_pool = exp(-alpha)
bound = k*per_pool
assert isclose(bound, exp(-1))
success = 1
for i in V0:
    pool = positive[i]
    m = len(pool)
    # LP lower bounds m*x >= sum(y) >= 1 and sum(z) >= m*x.
    assert m == k and a-b+m*d > 0
    x = F(1, m)
    y = [x for j in pool]
    z = [x for j in pool]
    assert sum(y) == 1 and all(0 <= v <= x <= w for v, w in zip(y, z))
    assert sum(z) == m*x == sum(y)  # equality forces every entry to equal x

    # Algorithm 2: intervals for the single threshold of this center.
    cuts = sorted({0, alpha*x, *(alpha*v for v in y), 1})
    assert cuts[-1] == 1
    miss = [0]*m
    joint = 0
    feasible = set()
    for left, right in zip(cuts, cuts[1:]):
        live = [left < alpha*v for v in y]
        seeded = left < alpha*x or any(live)
        for j, hit in enumerate(live):
            if not hit:
                miss[j] += right-left
        if any(live):
            assert seeded
            feasible.add(sum(live))
        else:
            joint += right-left
    assert feasible == {k} and isclose(joint, 1-alpha/k)
    assert all(v == joint for v in miss) and prod(miss) < per_pool < joint
    success *= 1-joint
assert isclose(success, (alpha/k)**k) and 1-success > bound
print(f'joint {joint:.4f}, product {prod(miss):.4f}, per-pool bound {per_pool:.4f}')
print('success, failure, failure bound:', success, 1-success, bound)

# All stars are identical. Include the non-seeding factors for all leaves.
def likelihood(r):
    return q * (1-q)**k * p**r * (1-p)**(k-r)

best = max(range(1, k+1), key=likelihood)
assert best == 1
opt = -k*log(likelihood(best))
output = -k*log(likelihood(feasible.pop()))
assert isclose(opt, k*(2*a+(2*k-1)*b))
assert isclose(output, k*((k+1)*a+k*b))
factor = 2 + 2*log(k)
assert output/opt > factor
print('OPT, output:', opt, output)
print(f'ratio {output/opt:.4f}, factor {factor:.4f}')
print('OK')
