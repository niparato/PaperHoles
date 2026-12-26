from fractions import Fraction as Q
from math import inf


edges = 'AB BC CD DA AF FE AH HG AL'.split()
levels = (2, 4)
delta = Q(1, 8)
assert 0 < delta < Q(1, 4)
common = dict(A=0, B=1, D=Q(5, 4), E=Q(1, 2), F=Q(11, 4),
              G=Q(3, 4), H=3, L=Q(7, 2))
f = dict(common, C=2-delta)
g = dict(common, C=2+delta)


def barcode(h):
    # Insert each vertex with all edges to earlier vertices. Component
    # labels are birth times; the older component survives a merge.
    assert set(h) == set(''.join(edges))
    assert len(set(h.values())) == len(h) and max(h.values()) <= levels[-1]
    labels = {}
    components, cycles = [], []
    for v in sorted(h, key=h.get):
        t = h[v]
        labels[v] = t
        for a, b in edges:
            if max(h[a], h[b]) != t:
                continue
            old, young = sorted((labels[a], labels[b]))
            if old == young:
                cycles.append((t, inf))
            else:
                if young < t:
                    components.append((young, t))
                for u in labels:
                    if labels[u] == young:
                        labels[u] = old
    assert len(set(labels.values())) == 1
    components.append((labels['A'], inf))
    return sorted(components), cycles


def evaluate(h, expected_margin=delta):
    bars = barcode(h)
    assert bars[0] == [(0, inf), (Q(1, 2), h['F']), (Q(3, 4), 3)]
    assert bars[1] == [(h['C'], inf)]
    margin = min(abs(t-s) for t in levels for s in h.values())
    assert margin == expected_margin
    points = [tuple(sum(l <= t < r for l, r in intervals) for intervals in bars)
              for t in levels]
    (x, y), (u, v) = points
    assert x != u
    b = Q(v-y, u-x)
    a = y-b*x
    print(' '.join(f'{k}={s}' for k, s in h.items()), 'margin', margin)
    print('bars', bars, 'thresholds', levels, 'points', points, 'fit', a, b)
    return bars, points, (a, b)


print('Section 3.2: Betti pairs, not Definition 3.1 counts')
assert max(abs(f[v]-g[v]) for v in f) >= delta
p, z, fit = evaluate(f)
q, w, other = evaluate(g)
assert z == [(3, 1), (1, 1)] and w == [(3, 0), (1, 1)]
assert fit == (1, 0) and other == (Q(3, 2), -Q(1, 2))


def cost(left, right):
    return sum(max(abs(a-c), 0 if b == d else abs(b-d))
               for (a, b), (c, d) in zip(left, right, strict=True))


# Matching sorted bars has zero cost, hence is optimal by nonnegativity.
water = cost(p[0], q[0])
gap = sum(abs(a-b) for a, b in zip(fit, other))
assert water == 0 and gap == 1 and gap > water
hausdorff_sq = max(min((x-u)**2 + (y-v)**2 for u, v in target)
                   for source, target in ((z, w), (w, z)) for x, y in source)
assert hausdorff_sq == 1 and hausdorff_sq > (4*water)**2
print('Theorem 3.4: coefficient gap', gap, 'W1', water)
print('Appendix C, p. 25, (2):', hausdorff_sq**0.5, '>', 4*water)

for d in (delta, delta/8):
    assert 0 < d < Q(1, 4)
    left = dict(common, C=Q(5, 2), F=2-d)
    right = dict(common, C=Q(5, 2), F=2+d)
    p, z, fit = evaluate(left, d)
    q, w, other = evaluate(right, d)
    assert z == [(2, 0), (1, 1)] and w == [(3, 0), (1, 1)]
    assert fit == (2, -1) and other == (Q(3, 2), -Q(1, 2))
    gap = sum(abs(a-b) for a, b in zip(fit, other))
    total = cost(p[0], q[0]) + cost(p[1], q[1])
    assert p[1] == q[1] and total == 2*d
    # The difference is nonnegative and linear on each unit edge.
    diff = {v: right[v]-left[v] for v in left}
    assert min(diff.values()) >= 0
    areas = {e: Q(sum(diff[v] for v in e), 2) for e in edges}
    assert areas['AF'] == areas['FE'] == d
    norm = sum(areas.values())
    assert norm == 2*d and gap == 1 and gap/norm == gap/total == 1/(2*d)
    print('Corollary 3.5: delta', d, 'matching cost', total, 'L1', norm,
          'gap', gap, 'required C at least', gap/norm)
print('OK')
