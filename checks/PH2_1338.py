from fractions import Fraction as F
from math import sqrt

n, r, b = 32, 1, 2
A, B = F(1, 4), F(4)
C, sigma, eta = F(1), F(1, 30), F(1, 16)
beta = F(1, 2)
M, N = A*A, B*B
assert A*B == 1 and M > 0 and N > 0 and n > r
# W0=0, so W=Z=E11: the losses have derivatives W11-2 and W12+1/30.
W11, W12 = A*B, F(0)
assert (W11-2, W12+F(1, 30)) == (F(-1), F(1, 30))
# G1=-E11, G2=E12/30: horizontal lift, and induced tangent.
def lift(g11, g12):
    da1 = g11/(2*B)
    db1 = g11/(2*A)
    db2 = g12/A
    return da1, db1, db2
l1 = lift(F(-1), F(0))
l2 = lift(F(0), F(1, 30))
for g, l in [((F(-1), F(0)), l1), ((F(0), F(1,30)), l2)]:
    assert (l[0]*B + A*l[1], A*l[2]) == g
    assert sum(t*t for t in g) <= C*C
avg = tuple((a+c)/b for a,c in zip(l1,l2))
noise_a = sigma*C/b/B
noise_b = sigma*C/b/A
assert avg == (F(-1,16), F(-1), F(1,15))
assert avg[0]/noise_a == -15 and avg[1]/noise_b == -15 and avg[2]/noise_b == 1
floor_a = (sigma*C/b)**2/N
floor_b = (sigma*C/b)**2/M
assert floor_a == noise_a**2 and floor_b == noise_b**2
# m=(1-beta)*noise*w, V=(1-beta)*noise^2*|w|^2/n.
# Thus m/sqrt(V+floor)=4w/sqrt(64+|w|^2).
assert (1-beta)**2 / ((1-beta)/n) == 16
assert 1 / ((1-beta)/n) == 64
# On the specified event, x1=-15 and |x|^2<=257.
# X11 >= 1+15/sqrt(321) > 11/6; below-first column
# has norm <= sqrt(32/321) < 1/3. Best-rank-one error
# is bounded by this norm, by the first-row candidate.
assert 321 < 18**2 and F(32,321) < F(1,9)
assert F(1)+F(15,18)-F(1,3) == F(3,2)
# Markov and independent symmetric Gaussian.
expected = n-1
probability = (1-F(expected,32))*F(1,2)
assert probability == F(1,64)
# D0 and deletion: at q=1 the batch contains all records.
d0 = (lift(F(0), F(0)), l2)
deleted = d0[1:]
assert len(d0) == b and len(deleted) == 1
for records in (d0, deleted):
    size = len(records)
    mean = tuple(sum(col)/size for col in zip(*records))
    scales = (sigma*C/size/B, sigma*C/size/A)
    assert mean == (0, 0, scales[1])  # x=(I-E11)U, y=e2+V
    for scale, gram, base in zip(scales, (N, M), (noise_a, noise_b)):
        # Coefficients of w and ||w||^2 for the same Gaussian draws.
        first = (1-beta)*scale
        second = (1-beta)*scale**2/n
        floor = (sigma*C/size)**2/gram
        ratio = F(b, size)
        assert first == ratio*(1-beta)*base
        assert second == ratio**2*(1-beta)*base**2/n
        assert floor == ratio**2*base**2 > 0
        assert first**2/second == 16 and floor/second == 64
# Both neighbors have x1=0 and |h(y)|<=4.
row_bound = 1 + eta*A*4
assert row_bound == F(17,16) and row_bound < F(3,2)
delta = F(1,128)
assert probability-delta == F(1,128)
# Corrected sampler, rank one, factors u and w of norms 3 and 7 (exact inverse square roots).
# For every unit input (Omega_A, Omega_B) the tangent noise of (19) is unchanged,
# and the corrected pair is its lift (14).
def dot(p, q):
    return sum(s*t for s, t in zip(p, q))
def tangent(xa, xb):
    return [[s*w[j] + u[i]*xb[j] for j in range(3)] for i, s in enumerate(xa)]
def off(p, v, share):  # p minus share times its projection onto v
    return [s - share*dot(p, v)/dot(v, v)*t for s, t in zip(p, v)]
u, w = [F(1), F(2), F(2)], [F(2), F(3), F(6)]
rm, rn, half = F(1, 3), F(1, 7), F(1, 2)
assert rm**2*dot(u, u) == 1 == rn**2*dot(w, w)
for k in range(6):
    omega = [F(int(i == k)) for i in range(6)]
    oa, ob = omega[:3], omega[3:]
    old_a, old_b = [s*rn for s in off(oa, u, 1)], [t*rm for t in ob]
    new_a = [s + half*t*rm*dot(ob, w)*rn**2 for s, t in zip(old_a, u)]
    new_b = [t*rm for t in off(ob, w, half)]
    Y = tangent(old_a, old_b)
    assert tangent(new_a, new_b) == Y
    assert new_a == off([dot(row, w)*rn**2 for row in Y], u, half)
    assert new_b == off([dot(col, u)*rm**2 for col in zip(*Y)], w, half)
lower_x = F(1) + F(15, 18)
print(f'dimension={n} X11>{lower_x} column<1/3 threshold={lower_x-F(1,3)} D0-row<={row_bound}')
print(f'x1={avg[0]/noise_a} floor-denominator={int(1/((1-beta)/n))} bound-denominator={15**2+n} probability>={probability} delta={delta}')
print(f'sigma={sigma} eta={eta} D-lift={avg[0]} gradients=-E11,E12/{(1/F(1,30)).numerator}')
print('corrected sampler: same tangent noise, and the pair is its lift (14)')
print('OK')
