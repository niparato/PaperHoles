from fractions import Fraction as Q
from math import factorial, isqrt

print('Theorem 3.8, p. 5, (13), (14); Assumption 3.1; proof pp. 16-17')
d = n = H = x = alpha = 1
m, y = 4096, 640
p, X, root = m*d, x*x, isqrt(m)
assert p > n and H == 1 and root**2 == m and alpha > 0
# g is half the square of the affine residual alpha*f-y (in prediction space).
mu = nu = 2*Q(1, 2)
assert mu == nu == alpha == 1
print('m =', m, 'sqrt(m) =', root, 'y =', y)

# Rational functions of q = exp(-2), with 0 < q < 1/4 by the exp series.
q_hi = Q(1, 4)
assert sum(Q(2**k, factorial(k)) for k in range(3)) > 1/q_hi
# Gaussian characteristic function at 2: E cos(2Z) = q.
# E cos^2 Z = (1+q)/2. Cancel the normalization symbolically.
cos_coeff = (Q(1, 2), Q(1, 2))
assert tuple(2*c for c in cos_coeff) == (1, 1)  # numerator equals 1+q
C2_lo, C_hi = Q(3, 2), Q(3, 2)
assert 2/(1+q_hi) > C2_lo and 2 < C_hi**2
# Both derivatives have amplitude C. S is the mean of iid sin^2 Z.
mean_lo = (1-q_hi)/2
threshold = Q(1, 4)
var_hi = Q(1, 4*m)
assert mean_lo > threshold
failure = var_hi/(mean_lo-threshold)**2
assert 0 < failure < 1
print('E S >', mean_lo, 'Var S <=', var_hi, 'probability >= 1 -', failure*m, '/', m, '=', 1-failure)
# Each fixed sign squares to one in the scalar Jacobian Gram matrix.
assert all(c*c == 1 for c in (-1, 1))
K_lo = X*C2_lo*threshold
l2_lo = K_lo/4
assert l2_lo > 0
width_hi = 3*C_hi*(l2_lo+1/nu)/(l2_lo+1/mu)*mu/l2_lo*X
assert n == nu == 1 and width_hi < root
rho_lo = l2_lo/(1+l2_lo)
assert 0 < rho_lo < 1
print('K >', K_lo, 'lambda^2 >', l2_lo, 'width RHS <', width_hi)

# Centering subtracts a second sum with the same absolute bound.
cap = 2*C_hi*m/root
V0 = Q(y*y, 2)
assert cap < y and V0 > 0
ratio_lo = (y-cap)**2/(2*V0)
# Strict upper bound for exp(-1), by truncating the positive series for e.
ratio_hi = Q('0.368')
assert 1/sum(Q(1, factorial(k)) for k in range(8)) < ratio_hi < ratio_lo
print('|f| <', cap, 'V0 =', V0, 'ratio >', f'{float(ratio_lo):.2f}', 'vs <', f'{float(ratio_hi):.3f}')
assert ratio_lo == Q('0.49')

# r0^2 = (C^2 S/4)/(C^2/m). Within the closed ball, the
# Jacobian norm drops by at most L*r0 = lambda from 2*lambda.
r_max = Q(root, 2)
assert r_max**2 == Q(m, 4)
# The scalar decay rate 2K/(rho+(1-rho)K) increases in K.
# At K=lambda^2=u it equals 1+u. Check the coefficients after
# clearing the factor 1+u from rho and 1-rho: denominator u+u.
assert 2*l2_lo/(rho_lo+(1-rho_lo)*l2_lo) == 1+l2_lo > 1
# No exit by t=1 forces |f(1)-y|^2 <= y^2/e, impossible.
forced_sq_hi = y*y*ratio_hi
actual_sq_lo = (y-cap)**2
assert forced_sq_hi < actual_sq_lo
print('r0 <=', r_max, 'squared residual if T >= 1 <', forced_sq_hi, 'but >', actual_sq_lo)
print('OK')
