from collections import deque
from itertools import combinations

V = {(x, 0) for x in range(-6, 19)} | {(0, 1), (0, 2), (7, 1), (7, 2)} | {(x, -5) for x in range(-6, 19)} | {(-6, y) for y in range(-5, 1)} | {(18, y) for y in range(-5, 1)}
N = {v: {w for w in V if abs(v[0]-w[0])+abs(v[1]-w[1]) == 1} for v in V}
b, e = (0, 0), (7, 0)
starts = [(-6, 0), (8, 0), (18, 0)]
goals = [(7, 2), (0, 2), (0, 1)]

def dist(s, target, banned=frozenset()):
    q = deque([(s, 0)])
    seen = set(banned) | {s}
    while q:
        v, d = q.popleft()
        if v == target:
            return d
        for w in N[v] - seen:
            seen.add(w); q.append((w, d+1))
    return None

def route(s, g, wait_at=None, wait=0):
    q = deque([s]); prev = {s: None}
    while q:
        v = q.popleft()
        if v == g: break
        for w in sorted(N[v]):
            if w not in prev:
                prev[w] = v; q.append(w)
    p = []
    while v is not None:
        p.append(v); v = prev[v]
    p.reverse()
    if wait_at is not None:
        i = p.index(wait_at); p[i:i] = [wait_at]*wait
    return p

def conflicts(p, q):
    get = lambda a, t: a[min(t, len(a)-1)]
    return [(t, 'vertex' if get(p,t)==get(q,t) else 'edge') for t in range(max(len(p),len(q))) if get(p,t)==get(q,t) or (t and get(p,t-1)==get(q,t) and get(q,t-1)==get(p,t))]

assert all(len(N[(x,0)]) == 2 for x in range(1,7))
assert len(N[b]) == len(N[e]) == 3
assert all(dist(starts[i], goals[i]) is not None for i in range(3))
root = [route(s,g) for s,g in zip(starts,goals)]
base = [len(p)-1 for p in root]
t = [dist(starts[0], e), dist(starts[1], b), dist(starts[2], b)]
bypass = [dist(starts[0], e, {(1,0)}), dist(starts[1], b, {(1,0)}), dist(starts[2], b, {(1,0)})]
assert base == [15,10,19] and t == [13,8,18] and bypass == [45,50,40]
assert all(conflicts(root[0], root[j]) for j in (1,2)) and not conflicts(root[1],root[2])
limits = [max(min(bypass[0]-1,t[j]+7) for j in (1,2)), min(bypass[1]-1,t[0]+7), min(bypass[2]-1,t[0]+7)]
assert limits == [25,20,20]
p = [route(starts[0],goals[0],(-1,0),3), root[1], route(starts[2],goals[2],(8,0),6)]
assert all(not conflicts(p[i],p[j]) for i,j in combinations(range(3),2))
costs = [len(x)-1 for x in p]
arrivals = [p[0].index(e),p[1].index(b),p[2].index(b)]
assert costs == [18,10,25] and arrivals == [16,8,24]
assert arrivals[0] <= limits[0] and arrivals[1] <= limits[1]
# Both branch lower bounds: any cheaper goal path must use its corridor exit.
assert all(dist(starts[i],goals[i],{[e,b,b][i]}) is None for i in range(3))
left = limits[0]+1+dist(e,goals[0]) + base[1]+base[2]
right = base[0]+sum(limits[i]+1+dist(b,goals[i]) for i in (1,2))
assert left == 57 and right == 60 and sum(costs) == 53 < min(left,right)
left_parts = [limits[0]+1+dist(e,goals[0]), base[1], base[2]]
right_parts = [base[0]] + [limits[i]+1+dist(b,goals[i]) for i in (1,2)]
assert left_parts == [28,10,19] and right_parts == [15,23,22]
min_limit = min(min(bypass[0]-1,t[j]+7) for j in (1,2))
assert arrivals[0] > min_limit

def cells_at_release(avoid=None):
    # Cells that a1 can occupy at time min_limit+1 when e is forbidden until min_limit,
    # optionally without a vertex or edge conflict with the path "avoid".
    now = {starts[0]}
    for s in range(min_limit+1):
        now = {w for v in now for w in N[v] | {v} if (w != e or s+1 > min_limit)
               and (avoid is None or (w != avoid[s+1] and (w, v) != (avoid[s], avoid[s+1])))}
    return now

# With minima, a1 can reach e at min_limit+1, but not without a conflict with the shortest path of a3.
inside = (root[2].index(e), root[2].index(b))
assert e in cells_at_release() and e not in cells_at_release(root[2]) and inside == (11, 18)
print('child individual bounds', left_parts, right_parts)
print('replacement minimum', min_limit)
print('with minima: a1 at e', min_limit+1, 'a3 in the corridor', inside)
for name, value in [('root costs',base),('exit times',t),('bypasses',bypass),('constraint limits',limits),('plan costs',costs),('plan exit times',arrivals),('total',sum(costs)),('child lower bounds',(left,right)),('proof comparison',(arrivals[0],t[2]+7,arrivals[1],t[1]))]: print(name, value)
print('OK')
