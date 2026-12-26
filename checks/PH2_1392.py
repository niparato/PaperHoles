from fractions import Fraction as F
from itertools import combinations, product

S = [(0, -1), (0, 1)]
x0, tau, gap = 1, F(1), F(2)
n, d, k = len(S), 2, 2
grid = [F(-1) + F(2*j, k) for j in range(k+1)]
points = sorted(set(x for x, _ in S) | {x0})
assert d >= (n-1).bit_length()+1
assert (len(points)-1).bit_length() <= d
assert all(y in (-1, 1) for _, y in S)
def loss(a):
    return sum((a[x]-y)**2 for x, y in S)/n
# All leaf labelings for two trees separated by the threshold 1/2.
assignments = []
for labels in product((-1, 1), repeat=k*len(points)):
    a = {x: F(sum(labels[j*len(points)+i] for j in range(k)), k)
         for i, x in enumerate(points)}
    assignments.append(a)
assert set(tuple(a[x] for x in points) for a in assignments) == set(product(grid, repeat=len(points)))
minimum = min(map(loss, assignments))
feasible = [a for a in assignments if loss(a) <= tau]
low, high = min(a[x0] for a in feasible), max(a[x0] for a in feasible)
assert minimum == 1 and (low, high) == (-1, 1)
assert high-low >= gap
# Source problem at depth d-1: two different constant trees average to the optimum.
source_losses = [loss({0: F(sum(v), k)}) for v in product((-1, 1), repeat=k)]
assert min(source_losses) == minimum
assert loss({0: F(1-1, 2)}) == 1 and loss({0: F(1)}) == loss({0: F(-1)}) == 2
print('Theorem 7, p. 5; Appendix B.1, p. 14')
print('n=2 d=2 k=2 S=((0,-1),(0,1)) x0=1 tau=1 g=2')
print('grid:', grid, 'minimum:', minimum, 'range:', low, high, 'gap:', high-low)
print('source minimum:', min(source_losses), 'depth:', d-1)

# Repair: fixed depth d, reduction from set splitting. Points are (x,t), x in R^(q+1).
def training_set(q, sets, d):
    zero = (F(0),)*(q+1)
    unit = [tuple(F(i == j) for i in range(q+1)) for j in range(q+1)]
    plus = [tuple(F(i in C) for i in range(q+1)) for C in sets]
    minus = unit+[tuple(-c for c in unit[q])]
    data = {a+(F(0),): 1 for a in plus} | {a+(F(0),): -1 for a in minus}
    for h in range(2, 2**d-1):
        data[zero+(F(h),)] = (-1)**h
        t, same = (1, [zero]+plus) if h % 2 == 0 else (2, minus)
        for a in same:  # opposite label on the segment from (a,0) to (0,h)
            data[tuple(c*(1-F(t, h)) for c in a)+(F(t),)] = (-1)**t
    return data
def value(p, cuts, labels):
    """Search tree with the leaves in order and a cut between neighbours; halving gives depth d."""
    if not cuts:
        return labels[0]
    h = (len(labels)+1)//2
    return value(p, cuts[:h-1], labels[:h]) if cuts[h-1](p) else value(p, cuts[h:], labels[h:])
def cut_off(u, v, y, data):
    """Does a point with label -y lie strictly between u and v?"""
    for w, label in data.items():
        i = next(i for i in range(len(u)) if u[i] != v[i])
        s = (w[i]-u[i])/(v[i]-u[i])
        if label == -y and 0 < s < 1 and all(b == a+s*(c-a) for a, b, c in zip(u, w, v)):
            return True
    return False
q = 3
family = [C for r in (2, 3) for C in combinations(range(q), r)]
systems = colorable = 0
for d in (2, 3):
    heights = range(2, 2**d-1)
    in_t = [lambda p, h=h: p[-1] < h-F(1, 2) for h in heights]
    signs = [(-1)**h for h in heights]
    beta = q*q+q+1
    assert len([1, -1, -1]+signs) == 2**d
    for r in range(1, len(family)+1):
        for sets in combinations(family, r):
            data = training_set(q, sets, d)
            x0 = (F(0),)*(q+2)
            full = data | {x0: 1}
            ends = [tuple(F(e*(i == q)) for i in range(q+2)) for e in (1, -1)]
            axis = [(F(0),)*(q+1)+(F(h),) for h in heights]
            single = [x0]+ends+axis  # one leaf each
            assert len(single) == 2**d
            assert all(full[u] != full[v] or cut_off(u, v, full[u], full)
                       for u, v in combinations(single, 2))
            assert all(full[u] != full[v] or cut_off(u, v, full[u], full)
                       for u in full if u[-1] == 0 for v in axis)
            low = [lambda p: sum(p[:q])-beta*p[-1] > F(3, 2)]+in_t
            assert value(x0, low, [1, -1]+signs) == -1
            assert all(value(p, low, [1, -1]+signs) == y for p, y in data.items())
            systems += 1
            valid = [c for c in product((0, 1), repeat=q)
                     if all(len({c[i] for i in C}) == 2 for C in sets)]
            colorable += bool(valid)
            for c in valid:
                def side(p, j):
                    return (sum(p[i] if c[i] == j else -q*p[i] for i in range(q))
                            + (-1)**j*p[q]+beta*p[-1] < F(1, 2))
                high = [lambda p: side(p, 1), lambda p: side(p, 0)]+in_t
                assert value(x0, high, [1, -1, -1]+signs) == 1
                assert all(value(p, high, [1, -1, -1]+signs) == y for p, y in data.items())
print('repair, d=2 and d=3, q=3: set systems:', systems, 'with a valid coloring:', colorable)
print('trees with value -1 at x0 always fit; trees with value 1 fit for every valid coloring')
print('OK')
