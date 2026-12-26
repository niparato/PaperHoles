from fractions import Fraction as F

# Rows are (state, coordinate, weight, passes).
rows = [('A', F(0), 9, True), ('A', F(1), 9, True),
        ('A', F(18), 1, False), ('B', F(20), 9, True),
        ('B', F(2), 5, False), ('B', F(5, 2), 5, False)]
assert len({x for _, x, _, _ in rows}) == len(rows)
passed = [x for _, x, _, ok in rows if ok]
distances = [min(abs(x-y) for y in passed) for _, x, _, _ in rows]
assert all(not (distances[i] <= distances[j]) or rows[i][2] >= rows[j][2]
           for i in range(len(rows)) for j in range(len(rows)))
assert sorted(set(zip(distances, [r[2] for r in rows]))) == [(0, 9), (1, 5), (F(3, 2), 5), (2, 1)]
sums = {s: sum(w for state, _, w, _ in rows if state == s) for s in ('A', 'B')}
assert sums['A'] == sums['B'] == 19
before = {x: F(1, 6) for _, x, _, _ in rows}
after = {x: F(w, 2*sums[s]) for s, x, w, _ in rows}
z = sum(before[x]*w for _, x, w, _ in rows)
assert all(after[x] == before[x]*w/z for _, x, w, _ in rows)
assert sum(before.values()) == sum(after.values()) == 1

# A passing policy puts t at 0, 1/2-t at 1, and 1/2 at 20.
# W1 is the integral of the absolute CDF difference. Its only variable
# term lies on (0,1), so its minimum occurs at the clipped source CDF at 0.
def w1(source, t):
    target = {F(0): t, F(1): F(1, 2)-t, F(20): F(1, 2)}
    points = sorted(set(source) | set(target))
    return sum(abs(sum(p for x,p in source.items() if x <= a) -
                   sum(p for x,p in target.items() if x <= a))*(b-a)
               for a,b in zip(points, points[1:]))

def minimum(source):
    t = min(F(1, 2), max(F(0), source[F(0)]))
    value = w1(source, t)
    assert value <= w1(source, F(0)) and value <= w1(source, F(1, 2))
    return t, value

t1, v1 = minimum(before)
t2, v2 = minimum(after)
assert (t1, t2) == (F(1, 6), F(9, 38))
assert (v1, v2) == (F(41, 12), F(325, 76)) and v2 > v1

# Total variation d(pi,pi') = 1 - sum of min(P,P'). For a passing pi' only the points 0, 1, 20 count.
def tv(source, t):
    return 1 - min(source[F(0)], t) - min(source[F(1)], F(1, 2)-t) - min(source[F(20)], F(1, 2))

assert all(w == max(r[2] for r in rows) for _, _, w, ok in rows if ok)
assert all(after[x] >= before[x] for x in passed)
# tv is convex and piecewise linear in t, with kinks only at P(0) and 1/2-P(1). So the minimum is at a
# kink or an endpoint, and an inequality that holds at all these t holds for every passing policy.
kinks = [F(0), F(1, 2)] + [k for s in (before, after) for k in (s[F(0)], F(1, 2)-s[F(1)])]
assert all(tv(after, t) < tv(before, t) for t in kinks)
u1, u2 = (min(tv(s, t) for t in kinks) for s in (before, after))
assert (u1, u2) == (F(1, 2), F(11, 38))

print('coordinates: 0 1 18 20 2 5/2; weights: 9 9 1 9 5 5')
print('distance/weight:', sorted(set(zip(distances, [r[2] for r in rows]))))
print('state weight sum:', sums['A'], 'Z:', z)
print('minimizers:', t1, t2)
print('W1:', v1, v2, 'increase:', v2-v1)
print('total variation:', u1, u2)
print('OK')
