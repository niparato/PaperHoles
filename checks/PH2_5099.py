from fractions import Fraction as F
from math import log

print('Theorem 4.4; Lemma 4.1; (14) pp. 17-18')
p, width, rare = F(1, 4096), F(1, 2**26), F(3, 4)
mu = ((F(5, 16), F(1, 4)), (F(1, 16), F(1, 4)))
M, K, d = len(mu), len(mu[0]), 2
lam, s = F(1, 5), F(3, 32)
assert 0 < p < 1 and 0 < width < rare < 1 and lam > 0
print(p, 'width 2^-26 =', width, rare, mu, s, lam)
# Affine means and nonnegative coordinates: endpoints suffice.
for u in (0, width, rare, 1):
    x = (1-u, u)
    assert min(x) >= 0 and sum(x) == 1
    for row in mu:
        for m, noise in zip(row, (0, s)):
            theta = (m, m)
            assert sum(map(abs, theta)) <= 1
            assert sum(t*z for t, z in zip(theta, x)) == m
            assert 0 <= m-noise <= m+noise <= 1
            assert (-noise + noise)/2 == 0
sigma2 = ((-s)**2+s**2)/2
assert sigma2 == F(9, 1024)
gaps = (mu[0][0]-mu[0][1], mu[1][1]-mu[1][0])
delta = min(gaps)
assert delta == F(1, 16) and mu[0][0]-mu[1][0] > lam
coef = 160*sigma2*d/min(delta, lam)**2
scale = 4*M*K
assert coef == 720 and scale == 16 and coef*log(scale) > d
print('means', *mu[0], *mu[1], 'variance proxy', sigma2, 'gaps', *gaps)
print('160 gives', coef, 'log scale', scale)
# Algorithm 5: for arm 2 even the extreme possible averages cannot split.
assert mu[0][1]+s-(mu[1][1]-s) < lam
low, high = mu[1][0], mu[0][0]
grid = [i*lam/4 for i in range(int(4/lam)+1)]
splits = [b for b in grid if low <= b-lam/2 and high > b+lam/2]
assert splits == [F(1, 5)]
b, = splits
assert low <= b-lam/2 < b < b+lam/2 < high
assert 2/lam**2 == 50
print('threshold', b, 'classification multiplier', 2/lam**2)

slope = 256
B = (1+p)/(1-p)
for u in (0, width):
    plus = (1+slope*u/s)/2
    assert 0 < plus < 1 and s*(2*plus-1) == slope*u
    assert max(plus, 1-plus)*2/(1-p) <= B
assert slope*width/s == F(1, 24576) < p
# Population OLS under Q in the equivalent basis (1,u).
eu, eu2 = width/2, width**2/3
det = eu2-eu**2
assert det > 0
m = mu[0][1]
er, eur = m+slope*eu, m*eu+slope*eu2
beta = (eur-eu*er)/det
alpha = er-beta*eu
assert (alpha, beta) == (m, slope)
cut = 150
excess = min(alpha+beta*u-m for u in (rare, 1))
assert excess == 192 and excess > cut > gaps[0]
print('minimum excess', excess)
print('slope', beta, 'max tilt', slope*width/s, 'B', B, 'cut', cut)
# Q(E_N) >= 1/2 eventually. log B < B-1 certifies a < 1 exactly.
assert B > 1 and coef*(B-1) < 1
a = coef*log(B)
c = 1/(2*B*scale**a)
threshold = min(delta/2, lam/4)
assert p*cut == F(75, 2048) > threshold == F(1, 32)
print('a about', f'{a:.7f}', 'c about', float(c))
print('Lemma threshold', threshold, 'vs', p*cut, 'tail cap 1/('+str(2*M*K)+'H)')
# Ratios to the lemma and (14) caps grow as H^(1-a), as does
# regret up to the factor 1-Ncls/H tending to one.
assert 2*M*K*c > 0 and 2*p*c > 0 and gaps[0]*p*c > 0 and 1-a > 0
# Corrected N: leverage of this design (basis (1,u), extreme points u=0 and u=1).
mean = (1-p)*eu+p*(rare+1)/2
var = (1-p)*eu2+p*(rare**2+rare+1)/3-mean**2
kappa = 1+max(mean, 1-mean)**2/var
assert kappa > d
# Chernoff at half the mean: exponent (1-log 2)/2 per unit N/kappa.
assert (1-log(2))/2 > 1/8
# With C = 128 both failure terms are at most (4dHMK)^-2 up to factors d and 2.
new = 128*kappa*(1+sigma2)/min(delta, lam)**2
assert new/(8*kappa) >= 2 and new*delta**2/(16*sigma2*kappa) >= 2
# Margins: grid rounding lam/8 and mean error lam/8 leave lam/4 of the lam/2 margin.
assert lam/2-lam/8-lam/8 == lam/4
print('leverage kappa about', round(float(kappa)), 'in place of d =', d)
print('OK')
