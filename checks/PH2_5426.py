from fractions import Fraction as Q
from math import isqrt
from statistics import mean

G, L, K = 4, 1, 1
shifts = (Q(3), Q(-3, 5), Q(-3, 5))
N = len(shifts)
eps, clip = 1, Q(1, 10)
a = A = w = 1
lower, upper = Q(1, 2), 2
m, M = eps, eps + G
eta, tau, beta = 1, 1, Q(1, 2)
T = 10000**2
h = Q(1, isqrt(T))
assert h > 0 and T*h*h == 1 and Q(1, T) < eta*h < 1
assert 0 <= beta < 1 and tau > 0 and 0 < lower < w < upper
assert K >= 1 and 0 < a <= A and 0 < m <= M and clip > 0


def grad(u):
    return min(G, max(-G, u))


# The derivative is continuous and affine on each of the three pieces.
for u, v in [(-G-1, -G), (-G, G), (G, G+1)]:
    assert 0 <= grad(v)-grad(u) <= L*(v-u)
    assert max(abs(grad(u)), abs(grad(v))) <= G
assert grad(0) == 0
x = moment = Q(0)
acc = 1
assert acc >= tau**2
local = [grad(x+s) for s in shifts]
g = mean(local)
directions = []
for gi in local:
    assert abs(gi) <= G
    theta = eps + abs(gi)  # sqrt(0 + gi**2) after reset
    assert m <= theta <= M
    directions.append(a*gi/theta)
assert min(map(abs, directions)) > clip
delta = mean([-w*h*d for d in directions])
next_moment = beta*moment + (1-beta)*delta
next_acc = acc + delta**2
root = isqrt(int(next_acc))
assert root**2 == next_acc
next_x = x + eta*next_moment/(root+tau)
assert delta == 0 and (next_x, next_moment, next_acc) == (x, moment, acc)
assert g*g == Q(9, 25) > 0
print('gradients:', *local, 'mean:', g, 'directions:', *directions)
print('clip:', clip, 'delta:', delta, 'squared gradient:', g*g)

# Lemma E.2 and the clipping inequality at r=t, client 1.
phi = h*upper*K*(K+1)*A*G/(2*m)
assert max(abs(w*h*d) for d in directions) <= phi
cross_L = 2*G/(h*clip)
lhs = (g-local[0])**2
rhs = 2*cross_L*phi**2
assert abs(x-x) < h*clip and lhs > rhs
print('p. 45: Phi/h =', phi/h, 'L_tilde*h =', cross_L*h)
print('T =', T, 'h =', h, 'left =', lhs, 'right =', rhs, '=', rhs/h, '* h')
print('OK')
