from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from math import isqrt

getcontext().prec = 90
K, T = 2**40, 2**400
p, delta, sigma = F(3, 4), F(1, 2**8), 1
assert K > 1 and T > 1 and F(1, 2) < p < 1 and 0 < delta < 1
root = isqrt(T)
gap = F(isqrt(K), 4 * root)
assert root**2 == T and gap**2 == F(K, 16*T) and 0 < gap <= 1
assert gap == F(1, 2**182)
print('K=2^40 T=2^400 delta=2^-8 gap=2^-182; Algorithm 1 line 15, Appendix E.3 p. 22')

# Sparse rows. Relabel the least-played latent candidate as 2 for algebra only.
j = 2
X, U = {1: 1}, {j: 1}
def dot(x, y):
    return sum(v*y.get(i, 0) for i, v in x.items())

basis = range(2, K+1)
d = 1
assert len(basis) == K-d and j in basis and dot(X, X) == 1 and dot(X, U) == 0
# Each augmented column a has its sole 1 in row a, including column 1.
assert range(1, 2).stop == basis.start and basis.stop == K+1
smin = smax = 1  # Gram diagonal all ones, off-diagonals zero
for theta, expected in [(0, 0), (gap, 1)]:
    means = {i: theta*v for i, v in U.items()}
    assert max(map(abs, means.values())) <= 1 and dot(X, means) == 0
    dh = sum(i in basis and v != 0 for i, v in means.items())
    assert dh == expected
variance = 1  # Gaussian log mgf is variance * lambda^2 / 2
assert variance <= sigma**2

count_bound = F(T, K-1)
kl = gap**2 * count_bound / (2*variance)
tv_squared = kl/2
markov = count_bound / (T//2)
assert kl == F(K, 32*(K-1)) < F(1, 16)
assert markov == F(2, K-1) < F(1, 4)
assert tv_squared < (F(1, 4)-markov)**2
assert tv_squared == F(K, 64*(K-1))
print('KL <= K/[32(K-1)] < 1/16; TV^2 <= K/[64(K-1)]; Markov + Pinsker < 1/4')

log_arg = 2*K*T*T/delta
exponent = log_arg.numerator.bit_length()-1
assert log_arg == 2**exponent and exponent == 849
L = D(2).ln()*exponent
ce = (8*K)**3 * F(smax**2, smin**2)/(1-p)**2
assert L < exponent and ce*exponent+1 < T-1

def dec(x):
    return D(x.numerator)/x.denominator

scale = F(sigma*smax, smin)/p
terms = (dec(2*ce/root)*L, dec(F(4,K-1)), 2*(2*dec(2/delta).ln()).sqrt(),
         dec(4*delta/root), dec(32*scale)*(2*(d+dh)*L).sqrt())
upper = sum(terms)
lower = gap*T/(2*root)
assert lower == 2**17 and upper < 2078 < lower
assert F(3,4)*lower > 2078 and 6*delta < F(3,4)
print(f'L={exponent} log 2; bound/sqrt(T) about {upper:.6f} < 2078')
print(f'lower/sqrt(T)=2^17={lower}; allowed failure={6*delta}')

# Theorem 2 at T-1, squared radius times T, with log bounded by 849.
for h in (0, dh):
    radius_sq_bound = (8*scale)**2 * 2*(d+h)*exponent*F(T,T-1)
    assert radius_sq_bound < 640**2 < lower**2
separation = 1-2*3*delta
assert separation > F(1,4) and tv_squared < separation**2
print(f'prediction radius * sqrt(T) < 640; required TV >= {separation}')
print('OK')
