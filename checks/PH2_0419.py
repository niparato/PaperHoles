from fractions import Fraction as F

# One client, one sample (1/2, +1), features in [0, 1], norm |.|, label cost 2, radius 3/8.
half, eps, kap = F(1, 2), F(3, 8), F(2)
assert 0 <= half <= 1 and eps > 0 and kap > 0
print('Theorem 1 (p. 5): one client, sample (1/2, +1), kappa =', kap, 'radius =', eps)


def loss(w, x, y):
    return max(F(0), 1 - y * w * x)


def cost(x, y):
    return abs(x - half) + (kap if y == -1 else 0)


# Worst-case risk f(w) of problem (5). For each label, loss - lam*|x - 1/2| is convex on
# [0, 1/2] and on [1/2, 1], so x = 0, 1/2, 1 suffice. A mixture and a dual value meet.
PTS = [(x, y) for x in (F(0), half, F(1)) for y in (1, -1)]


def worst(w):
    c = [(loss(w, x, y), cost(x, y), (x, y)) for x, y in PTS]
    mix = [(l, [(F(1), p)]) for l, d, p in c if d <= eps]
    for l1, d1, p1 in c:
        for l2, d2, p2 in c:
            if d1 < eps < d2:
                t = (eps - d1) / (d2 - d1)
                mix.append(((1 - t) * l1 + t * l2, [(1 - t, p1), (t, p2)]))
    val, q = max(mix)
    lams = [F(0)] + [(a[0] - b[0]) / (a[1] - b[1]) for a in c for b in c if a[1] != b[1]]
    assert val == min(s * eps + max(l - s * d for l, d, _ in c) for s in lams if s >= 0)
    return val, q


def f(w):
    return worst(F(w))[0]


grid = [F(k, 10) for k in range(-100, 201)]
for w in grid:
    assert f(w) == (1 - w / 8 if w <= 2 else F(3, 4) if w <= 4 else 3 * (1 + w) / 20) if w >= 0 else f(w) > 1
q9 = [(F(17, 20), (half, 1)), (F(3, 20), (F(1), -1))]
assert sum(m * cost(*p) for m, p in q9) == eps and sum(m * loss(9, *p) for m, p in q9) == F(3, 2) == f(9)
assert all(loss(3, x, y) <= 2 * cost(x, y) for x, y in PTS) and f(3) == 2 * eps == F(3, 4) == min(map(f, grid))
print('f(9) = 3/2 with masses 17/20 and 3/20; min f = 3/4, attained on [2, 4]; f(0) =', f(0))


# Problem (7) for w > 0, sign = -1 as printed, sign = +1 with the q-terms reversed.
# Feasible points on a grid; the bound -w/8 - w*beta- holds at each of them.
def feasible():
    for i in range(16):
        bm = F(i, 80)
        for j in range(-30, 31):
            for k in range(-i, i + 1):
                qp, qm = F(j, 80), F(k, 160)
                if abs(qp) + abs(qm) + kap * bm <= eps and 0 <= half * (1 - bm) - qp <= 1 - bm:
                    yield 1 - bm, bm, qp, qm


POINTS = list(feasible())


def solve7(w, sign):
    val = {}
    for bp, bm, qp, qm in POINTS:
        val[bp, bm, qp, qm] = -(bp - bm) * w / 2 + sign * w * (qp - qm)
        assert val[bp, bm, qp, qm] <= -w / 8 - w * bm
    top = [p for p in val if val[p] == -w / 8]
    assert len(top) == 1
    return top[0]


def v_of(w, bp, bm, qp, qm):          # Proposition 3 (p. 5); an atom of mass 0 adds 0
    v = F(0)
    for beta, q, s in ((bp, qp, 1), (bm, qm, -1)):
        if beta:
            z = half - q / beta
            assert 1 - s * w * z != 0
            v += -s * beta * z if 1 - s * w * z > 0 else 0
    return v


for sign, x in ((-1, F(7, 8)), (1, F(1, 8))):
    w = F(9)
    for t in range(1, 4):             # v = 0, hence w never changes
        p = solve7(w, sign)
        assert p == (1, 0, sign * eps, 0) and half - p[2] == x and 1 - w * x < 0 and v_of(w, *p) == 0
        w -= F(1, t) * v_of(w, *p)
    assert w == 9 and f(w) - f(3) == F(3, 4)
    print('w = 9, sign %+d: sample moves to %s, 1 - 9x = %s, v = 0, w stays at 9' % (sign, x, 1 - 9 * x))

# Start w = 0 (p. 24) with the q-terms reversed: v <= -1/8 at 0, v = -1/8 below 8, v = 0 above 8.
assert max(v_of(F(0), *p) for p in POINTS) == F(-1, 8)
assert all(v_of(w, *solve7(w, 1)) == (F(-1, 8) if w < 8 else 0) for w in map(F, (F(1, 10), 1, 4, 7, F(79, 10), F(81, 10), 9, 50)))
assert f(8) == F(27, 20) > f(0) == 1 and all(f(w) >= f(8) for w in grid if w >= 8)
print('reversed sign, start 0 (p. 24): ends at some w >= 8, f(8) =', f(8))

# (15a) on p. 19 fails: the distribution (6) has risk 0 at w = 9 and f has slope 3/20 there.
assert loss(9, F(7, 8), 1) == 0 and f(10) - f(9) == f(9) - f(F(8)) == F(3, 20)
print('(15a), p. 19: risk 0 instead of 3/2, slope of f at 9 = 3/20; proof of Theorem 1: p. 20')


# Repair: mass that stays at the sample is allowed. The worst mixture above has this form,
# its v is a subgradient, and the iteration from w = 9 ends in [2, 4].
def v_new(w):
    return sum(-m * y * x for m, (x, y) in worst(w)[1] if 1 - y * w * x > 0)


assert v_new(F(9)) == F(3, 20)
assert all(f(u) >= f(w) + v_new(w) * (u - w) for w in grid[::7] for u in grid[::5])
w = F(9)
for t in range(1, 60):
    w -= F(10, t) * v_new(w)
assert 2 <= w <= 4
print('repair: the start 9 with step 10/t ends at', round(float(w), 3), 'in [2, 4]')
print('OK')
