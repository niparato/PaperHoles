from fractions import Fraction as F
from itertools import product
from collections import deque

n = 5
gamma = F(9, 10)
f = ((0, 0), (0, 1), (0, 0), (2, 2), (1, 3))
p = ((F(1, 2), F(1, 2)), (F(1, 10), F(9, 10)),
     (F(1, 2), F(1, 2)), (F(1, 2), F(1, 2)),
     (F(1, 2), F(1, 2)))
# Squared distances from the goal for the specified coordinates.
coords = ((0, 0), (1, 0), (-1, 0), (1, 1), (-1, 1))
phi = tuple(x*x + y*y for x, y in coords)

def solve(a, b):
    a = [list(map(F, row)) + [F(v)] for row, v in zip(a, b)]
    for j in range(len(b)):
        i = next(i for i in range(j, len(b)) if a[i][j])
        a[j], a[i] = a[i], a[j]
        q = a[j][j]
        a[j] = [v/q for v in a[j]]
        for i in range(len(b)):
            if i != j:
                q = a[i][j]
                a[i] = [x-q*y for x, y in zip(a[i], a[j])]
    return [row[-1] for row in a]

# Shortest path distances by reverse breadth-first search.
d = [None]*n
d[0] = 0
queue = deque([0])
while queue:
    t = queue.popleft()
    for s in range(n):
        if d[s] is None and t in f[s]:
            d[s] = d[t] + 1
            queue.append(s)
assert d == [0, 1, 1, 2, 2]
assert all(sum(row) == 1 and all(x > 0 for x in row) for row in p)
assert all(0 <= t < n for row in f for t in row) and f[0] == (0, 0)
assert all(any(d[t] == d[s]-1 for t in f[s]) for s in range(1, n))
assert all(phi[s] <= phi[t] for s in range(n) for t in range(n) if d[s] <= d[t])
delta = min(phi[t]-phi[s] for s in range(n) for t in range(n) if d[t] == d[s]+1)
assert delta == 1
assert all(d[u] <= d[v] for s in range(n) for t in range(n)
           if d[t] == d[s]+1 for u in f[s] for v in f[t])

# Discounted occupancy moment under the stochastic data policy.
a = [[F(int(i == j)) for j in range(n)] for i in range(n)]
b = [F(0)]*n
for s in range(n):
    for act in range(2):
        t = f[s][act]
        a[s][t] -= gamma*p[s][act]
        b[s] += p[s][act]*(1-gamma)*phi[t]
m = solve(a, b)
ma = [[(1-gamma)*phi[t] + gamma*m[t] for t in row] for row in f]
assert all(m[s] == sum(p[s][act]*ma[s][act] for act in range(2)) for s in range(n))
# Enumerate all deterministic stationary policies and solve their exact values.
values = []
for policy in product(range(2), repeat=n):
    mat = [[F(int(i == j)) for j in range(n)] for i in range(n)]
    reward = []
    for s, act in enumerate(policy):
        mat[s][f[s][act]] -= gamma
        reward.append(-ma[s][act])
    values.append(solve(mat, reward))
v = [max(value[s] for value in values) for s in range(n)]
q = [[-ma[s][act] + gamma*v[f[s][act]] for act in range(2)] for s in range(n)]
assert all(v[s] == max(q[s]) for s in range(n))
assert f[4][0] == 1 and d[1] == 1 and d[f[4][1]] == 2
assert m[1] > m[3] and q[4][0] < q[4][1]
assert ma[4][0] > ma[4][1]
print('gamma =', gamma, '; delta =', delta)
print('layers =', d, '; phi =', phi)
print('M =', ', '.join(map(str, m)))
print('M(4, a0), M(4, a1) =', *ma[4])
print('V* =', ', '.join(map(str, v)))
print('Q*(4, a0), Q*(4, a1) =', *q[4])
print('Q gap =', q[4][1]-q[4][0])
print('policy count =', len(values))
print('OK')
