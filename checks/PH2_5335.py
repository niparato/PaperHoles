from fractions import Fraction as Q
from math import isqrt

print('Theorem 4.1 p. 5; (10), (11), (13); Lemma B.5 p. 16; (56), (57) p. 18')
q = Q(1, 3)
assert 0 < q < 1
# At pole zero the kernel coefficients are lambda_k. Sum their
# squared weighted norms by separating the two geometric series.
lam0 = q**0
mass = (lam0 + 2*q/(1-q))**2
norm = isqrt(mass.numerator)
assert norm > 0 and norm**2 == mass == 4
atom_scale = Q(1, norm)
assert atom_scale**2 * mass == 1
print('sum lambda, evaluation bound, atom scale:', mass, norm, atom_scale)

r0 = Q(1) - 0
feature = Q(1)
assert r0 == feature
# Only mode zero pairs with r0; its phase is one at every pole.
pair = r0 * (atom_scale * lam0) / lam0
rho0 = rho1 = Q(1, 2)
gamma = eps = Q(1, 4)
assert 0 < rho0 <= rho1 < 1 and gamma > 0 and eps > 0
assert abs(pair) - rho1 * abs(pair) == gamma
print('pair, rho, gamma, epsilon:', pair, rho1, gamma, eps)

# Represent these functions by (zero mode, multiplier of lambda_k
# for k != 0). At nonzero k each independent weight multiplies zero.
projection = (pair * atom_scale * lam0, pair * atom_scale)
r1 = (r0 - projection[0], -projection[1])
assert projection == (Q(1, 4), Q(1, 4))
print('T1, r1:', *projection, *r1)
nonzero_mass = mass - lam0
assert nonzero_mass > 0
# Minimize over the free constant output by matching the zero mode.
def best_constant_error2(target):
    return target[1]**2 * nonzero_mass

err2 = best_constant_error2(r1)
proof2 = best_constant_error2(projection)
limit = eps / 4  # upper bound for epsilon/(4 L_GELU)
assert err2 == Q(3, 16) and err2 > eps**2
assert proof2 == err2 and proof2 > limit**2
print('dual and spectral squared lower bounds:', err2, proof2)
print(f'lower bound sqrt({err2.numerator})/{isqrt(err2.denominator)}, (57) threshold at most {limit}')
print('OK')
