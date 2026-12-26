from collections import Counter
from fractions import Fraction as F

n, stages = 201, 34
eps = delta = F(1, 2)
g = F(1, 6000*n)
f = lambda x: 0
# Pair numbers 1..200 are private, then three per stage.
days = [(j, y) for j in range(1, n + 3*stages) for y in (0, 1)]
T = len(days)
L = (stages+1)*n
r = stages*n+1
assert 0 < eps <= 1 and 0 < delta <= 1 and 0 < g <= 1 and g.numerator == 1
eta = n*(3*g+6*f(g)/(T*g))
assert eps**2*delta/4 > eta
bound = n/(eps**2*delta/4-eta)
intro = 2*n/(eps**2*delta)
print('Protocol 9, pp. 62, 63; E.3, E.4, 1.8, 2.4, 2.19')
print(n, n-1, stages, 3*stages, T, L, 6000, g, eta, eps**2*delta/4, bound, float(bound), intro)
# Store predictions in tenths. A missing prior message has its own bucket.
bucket = {x: min(int(F(x, 10)/g), int(1/g)-1) for x in range(11)}
bucket[None] = None
assert len(set(bucket.values())) == len(bucket)
last = {d: [None]*n for d in days}
counts = {d: Counter() for d in days}
stop = {}
reached = {}
loss = {}
for k in range(1, L+1):
    s, i = divmod(k-1, n)  # i=0 is agent 1; s counts completed cycles
    active = [d for d in days if d not in stop]
    reached[k] = len(active)
    groups = Counter()
    for d in active:
        j, y = d
        stage = (j-n)//3+1 if j >= n else None
        a = last[d]
        if i == 0:
            p = 10*y if stage == s else 5
            for other in range(1, n):
                groups[other, bucket[a[other]], p] += 10*y-p
        else:
            p = 5
            if s < stages:
                future = 3*(s+1) < i <= 3*stages
                if j == i or (stage == s+1 and not y):
                    p = 2
                elif stage == s+1 and y:
                    p = 8 if future else 10
                elif future and j == n+i-1:
                    p = 8
            groups[0, bucket[a[0]], p] += 10*y-p
        assert 0 <= p <= 10 and 0 <= y <= 1
        c = counts[d]
        if a[i] is not None:
            c[a[i]] -= 1
            if not c[a[i]]:
                del c[a[i]]
        c[p] += 1
        a[i] = p
        if k >= n:
            # The strict threshold in tenths is 2.5.
            agrees = all(abs(p-v) <= 2 for v in c)
            assert agrees == all(abs(a[0]-v) <= 2 for v in c)
            if agrees:
                stop[d] = k
    assert all(v == 0 for v in groups.values())
    if k in (1, r):
        loss[k] = {d: (F(last[d][0], 10)-d[1])**2 for d in active}
assert len(stop) == T
for (j, y), k in stop.items():
    if j < n:
        assert k == r+j
    else:
        assert k == ((j-n)//3+1)*n+1
survivors = {d for d in days if stop[d] > r}
share = F(len(survivors), T)
assert share > delta and r > bound > intro
print(F(5-2,10), eps/2, r, reached[r], len(survivors), share)
for b in (bound, intro):
    assert sum(k <= b for k in stop.values()) < (1-delta)*T
assert reached[r] >= delta*T and reached[r+1] == len(survivors)
lhs = sum(loss[1][d]-v for d, v in loss[r].items())
rhs = r*((eps/2-g)**2*reached[r+1]/n-2*g*T-6*f(g)/g)
assert lhs < rhs
print(lhs, rhs, f'{float(rhs):.2f}')
print('OK')
