from fractions import Fraction as F
from math import comb, exp

L = R = d = 1
beta, eps, delta = F(1, 2), F(1, 512), F(1, 4)
slope = F(1, 32)
sigma = lambda z: (z + 1) * slope
loss = lambda z, y: slope * (z * z / 2 + z) - y * z
assert 0 < eps < L * R and 0 < delta < 1
assert slope > 0 and slope <= beta and sigma(-1) == 0 and sigma(1) <= 1
assert abs(F(-1, 2)) <= L and abs(1) <= L and abs(1) <= R

# For fixed gap s, the weighted squared loss is minimized at these values.
# Its value r(1-r)(1-s)^2 decreases on [0,b].
for r in (F(1, 3), F(1, 2), F(2, 3)):
    for w in (F(0), F(1, 2), F(1)):
        b = beta * w * F(3, 2)
        vm, vp = r * (1 - b), r + (1-r) * b
        assert 0 <= vm <= vp <= 1 and vp - vm == b
        assert (1-r)*vm + r*(vp-1) == 0
        assert (1-r)*vm**2 + r*(vp-1)**2 == r*(1-r)*(1-b)**2
        assert vm >= F(1, 12) and vp >= vm
        assert vm * F(-1, 2) <= 0 and (vp - 1) <= 0
assert F(1, 3) * (1 - F(3, 4)) == F(1, 12) > sigma(1) == F(1, 16)

n = 54
prob = sum(F(comb(n, k), 2**n) for k in range(n//3, 2*n//3+1))
bound = 1 - 2 * exp(-n/18)
assert prob >= bound > 0.9 > float(delta)
alpha = eps / 6
smooth_end = (1 - 2*alpha)*sigma(1) + 2*alpha
assert alpha + (1 - 2*alpha)*beta == beta
assert smooth_end == F(517, 8192) < F(1, 12)

risk = (loss(F(1), 0) + loss(F(1), 1)) / 2
comp = (loss(F(-1, 2), 0) + loss(F(1), 1)) / 2
assert risk == F(-29, 64) and comp == F(-247, 512)
assert risk - comp == F(15, 512) > eps
r, b = F(1, 2), F(3, 4)
vm, vp = r*(1-b), r+(1-r)*b
assert (vm, vp) == (F(1, 8), F(7, 8))
assert vm > sigma(1) and vp > sigma(1)
clipped_inverse = lambda v: min(F(1), max(F(-1), 32*v-1))
lhs, rhs = vp-vm, beta*(clipped_inverse(vp)-clipped_inverse(vm))
assert lhs == F(3, 4) and rhs == 0 and lhs > rhs
print('Theorem 5 p. 33; Algorithms 3 and 4 p. 26; Eq. (11); Proposition 4 p. 30; Lemma 6')
print(f'beta={beta}, epsilon={eps}, delta={delta}, slope={slope}; n={n}')
print(f'Pr(E)={float(prob):.8f}, Hoeffding bound={bound:.8f}>0.9; exponent n/18')
print(f'b<=3/4, v_min=1/12, sigma(1)={sigma(1)}, smoothed endpoint={smooth_end}')
print(f'risks {risk} and {comp}; excess {risk-comp}')
print(f'population heads {vm}, {vp}; increment inequality {lhs} <= {rhs} fails')
print('OK')
