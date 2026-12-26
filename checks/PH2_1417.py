from fractions import Fraction as F
from math import exp, log, sqrt

# The polar integral of a two-dimensional N(0,vI) density outside radius R
# is exp(-R^2/(2v)); R^2=8 log M.
M, n = 4, 64
d, delta = 2, F(1, 4)
eps = F(1, 2*M)
train = F(1, M**4)
test = F(1, M)
assert d == len((0, 0))
assert abs(exp(-8*log(M)/2) - float(train)) < 1e-15
assert abs(exp(-8*log(M)/8) - float(test)) < 1e-15
assert 0 < eps < 1 and 0 < delta < 1
assert test - eps > -test + eps
no_hit = (1-train)**n
lower = no_hit/2
assert lower > delta
threshold = log(2)/(-log(1-float(train)))
assert n < threshold
# Precision matrices: I and I/4. Eigenvalues are positive.
precision_train, precision_test = F(1), F(1, 4)
assert precision_train > 0 and precision_test > 0
frobenius_sq = sum((precision_train-precision_test)**2 for _ in range(d))
assert frobenius_sq == F(9, 8)
assert max(precision_train for _ in range(d)) == 1
# p_te/p_tr = (1/4) exp(3r^2/8). The exponent of its
# square times p_tr is (3/4-1/2)r^2, so the integral diverges.
ratio_prefactor = (precision_test/precision_train)**F(d, 2)
ratio_exponent = (precision_train-precision_test)/2
integrand_exponent = 2*ratio_exponent-precision_train/2
assert ratio_prefactor == F(1, 4) and ratio_exponent == F(3, 8)
assert integrand_exponent == F(1, 4) > 0
print('d=2, M=4, n=64, delta=1/4, epsilon=1/8')
print('training tail=1/256, test tail=1/4, targets=±1/4')
print('failure lower bound about %.5f' % float(lower))
print('inverse covariance difference Frobenius norm = 3√2/4 =', sqrt(float(frobenius_sq)))
print('ratio exponent=3/8, squared-ratio integrand exponent=1/4; integral=+infinity')
print('OK')
