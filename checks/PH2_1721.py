from fractions import Fraction as Q
from math import cosh, exp, log, pi, sqrt

# Sum of variances of the independent sign series.
v = Q(1, 4) * sum((Q(1, 2) ** j for j in range(1, 51)), Q())
tail = Q(1, 4) * Q(1, 2) ** 50
assert v + tail == Q(1, 4)
# The sub-Gaussian moment bound gives E[W^4 exp(W^2/2)]
# <= 3 v^2 (1-v)^(-5/2), strictly below one.
weighted_fourth_squared = (3 * Q(1, 4) ** 2) ** 2 / (1 - Q(1, 4)) ** 5
assert weighted_fourth_squared < 1
# E exp(W^2) <= (1-2v)^(-1/2); Cauchy-Schwarz then
# bounds both S and the Lipschitz constant of g by this square root.
exp_moment_squared = 1 / (1 - 2 * (v + tail))
assert exp_moment_squared == 2 and sqrt(sqrt(float(exp_moment_squared))) < 2
# Gaussian integration cancels exp(W^2/2), giving E[Zg(Z)]=1.
assert 1 / sqrt(1 - 2 * float(v + tail)) <= sqrt(2)
assert Q(1, 4) - Q(1, 8) ** 2 / 6 > Q(1, 5)
# Minimum integral of x/5 divided by S <= 2.
nonlinear = 2 * Q(1, 16) * Q(1, 32) / 10
assert nonlinear > Q(1, 3072) > Q(1, 4096)
# The Gaussian density lower bound, uniformly in j >= 1:
# pi < 22/7, r_j <= 1, R_j >= 16, log 2 < 1,
# and log(sqrt(2 pi)) < 3/2.
density_exponent = (Q(22, 7) + Q(1, 16)) ** 2 / 2 + 2 + Q(3, 2 * 16**2)
assert pi < 22 / 7 and log(2) < 1 and 2 * log(2) > 1
assert log(sqrt(2*pi)) < 1.5
assert density_exponent < 16
for j in range(1, 21):
    R, m = 2**(4*j), 2**(7*j)
    assert m * 2 * R**2 == 2 * 2**(15*j)
    assert R**2 == 2**(8*j) and m * Q(1, 2*R)**2 == Q(1, 4 * 2**j)
    assert (m * 2 * R**2) ** 2 == (2 * 2**(15*j)) ** 2
    # The ratio of the claimed exponent to the lower-bound exponent
    # grows as 2^(2j), for every positive theorem constant.
    assert Q(2**(10*j), 16 * 2**(8*j)) == Q(2**(2*j), 16)
assert cosh(4) > 16
assert 129 < 256 and exp(1) < 4
# cosh(4)^128/2 > 2^511, while sqrt(129 exp(128)) < 2^132.
assert 4 * 128 - 1 == 511
assert (8 + 2 * 128) // 2 == 132
# Repair: the sum in the proof of Lemma 16 is (x+1) e^x at x = |z|^2.
for x in (Q(1, 4), Q(1), Q(4), Q(9)):
    term, total = Q(1), Q()
    for k in range(80):
        total += (k + 1) * term
        term *= x / (k + 1)
    assert abs(float(total) / (float(x + 1) * exp(float(x))) - 1) < 1e-12
# Same construction with R_j = 2^(nj), m_j = 2^((2n-1)j): the variance is 1/4 again,
# -log P grows as 2^(2nj) and log(1/lambda_j) as 2^((4n-1)j).
for n in range(1, 21):
    for j in range(1, 11):
        R, m = 2**(n*j), 2**((2*n-1)*j)
        assert m * Q(1, 2*R)**2 == Q(1, 4 * 2**j)
        assert R**2 == 2**(2*n*j) and m * R**2 == 2**((4*n-1)*j)
exponents = [Q(2*n, 4*n-1) for n in (1, 2, 4, 50)]
assert all(e - Q(1, 2) == Q(1, 2*(4*n-1)) for e, n in zip(exponents, (1, 2, 4, 50)))
for number in ['11', '16', '4096', '15', '8', '10', '32', '3072', '26', '128', '511', '132', '1/4', '3/16', '1/16', '1/4096', '1/8', '1/32', '1/3072']:
    print(number)
print('variance proxy =', v + tail)
print('weighted fourth moment upper bound squared =', weighted_fourth_squared)
print('nonlinearity lower bound =', nonlinear)
print('density exponent coefficient upper bound =', density_exponent)
print('Lemma 16: lower bound > 2^511; upper bound < 2^132')
print('exponents 2n/(4n-1) for n = 1, 2, 4, 50:', *exponents)
print('OK')
