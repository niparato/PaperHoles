from fractions import Fraction as F
from itertools import permutations

n = 3
v = [[12 if i == j else 0 for j in range(n)] for i in range(n)]
lo, hi = (7, 1, 1), (10, 10, 10)
total = 17
r = (7, 7, 3)
rp = (7, 5, 5)
identity = tuple(range(n))

def utility(rents, assignment):
    return tuple(v[i][assignment[i]] - rents[assignment[i]] for i in range(n))

def envy_free(rents, assignment):
    u = utility(rents, assignment)
    return all(u[i] >= v[i][j] - rents[j] for i in range(n) for j in range(n))

def feasible(rents):
    return sum(rents) == total and all(lo[j] <= rents[j] <= hi[j] for j in range(n))

def spread(u):
    return max(u) - min(u)

assert all(12 - hi[j] >= 2 and -lo[j] <= -1 for j in range(n))
assert all(sum(v[i][p[i]] for i in range(n)) < sum(v[i][i] for i in range(n)) for p in permutations(range(n)) if p != identity)
for rents in (r, rp):
    assert feasible(rents) and envy_free(rents, identity)
    assert all(not envy_free(rents, p) for p in permutations(range(n)) if p != identity)
u, up = utility(r, identity), utility(rp, identity)
assert u == (5, 5, 9) and up == (5, 7, 7)
# No distinct-room weak-envy edge can appear at any feasible rents.
assert all(v[i][i] - hi[i] > v[i][j] - lo[j] for i in range(n) for j in range(n) if i != j)
M = {j for j in range(n) if u[j] == min(u)}
Lf = {j for j in range(n) if r[j] == lo[j]}
Uf = {j for j in range(n) if r[j] == hi[j]}
assert M | Uf != set(range(n)) and M & Lf
frozen = M.copy()
Lf |= frozen
remaining = set(range(n)) - frozen
for extreme in (min, max):
    target = extreme(u[k] for k in remaining)
    M = {j for j in range(n) if u[j] == target}
    assert M == {2} and Lf | M == set(range(n))
assert sum(u) == sum(up) == sum(v[i][i] for i in range(n)) - total
# For any feasible allocation, m <= 12 - lo[0] = 5, and the other
# two utilities average (total utility - m)/2. This yields the bound.
max_m = v[0][0] - lo[0]
lower_bound = F(sum(u) - 3 * max_m, 2)
assert lower_bound == spread(up) and spread(u) - spread(up) == 2
M_final = {j for j in range(n) if u[j] == max(u)}
assert M_final == {2} and Lf == {0, 1}
delta = tuple(rp[j] - r[j] for j in range(n))
assert delta[1] < delta[2]

# Step 3 with capped upper bounds instead of frozen rooms, then Step 4 with the
# rooms of maximum utility. No distinct-room edges exist, so a set reaches only itself.
cap = tuple(min(hi[j], v[j][j] - min(u)) for j in range(n))
q = tuple(F(x) for x in r)
while True:
    w = utility(q, identity)
    top = {j for j in range(n) if w[j] == max(w)}
    low = {j for j in range(n) if q[j] == lo[j]}
    if top | low == set(range(n)) or any(q[j] == cap[j] for j in top):
        break
    down = set(range(n)) - top - low
    rate = F(len(top), len(down))
    step = min([cap[j] - q[j] for j in top] + [(q[j] - lo[j]) / rate for j in down]
               + [(max(w) - w[j]) / (1 + rate) for j in down] + [max(w) - w[j] for j in low - top])
    q = tuple(q[j] + step if j in top else q[j] - rate * step if j in down else q[j] for j in range(n))
assert feasible(q) and envy_free(q, identity) and q == rp
print('values:', v[0][0], 'bounds:', lo, hi, 'total:', total)
print('rents:', r, rp, 'utilities:', u, up, 'total utility:', sum(u))
print('spreads:', spread(u), spread(up), 'optimal lower bound:', lower_bound)
print('Case 2 changes:', delta[1], delta[2])
print('capped upper bounds:', cap, 'output with caps:', tuple(int(x) for x in q))
print('OK')
