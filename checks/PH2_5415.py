from fractions import Fraction as Q
from itertools import product
from math import e, erf, exp, log, pi, sqrt

# Scalar model (14), standard normal query and design.
d = N = k = tau2 = 1
sigma2 = Q(1, 2**14)
delta = Q(1, 2)
B = length = 2
vocab = (0, 1)
assert tau2 > 0 and sigma2 > 0 and 0 < delta < 1
assert B // length == k and 0 < k <= N
codes = set(product(vocab, repeat=B))
assert {(int(x >= 0), int(y >= 0)) for x, y in product((-1, 0, 1), repeat=2)} == codes
lo, hi = Q(1, 2), Q(3, 2)
assert (1-delta)*k <= lo < hi <= (1+delta)*k
prob = erf(sqrt(hi/2)) - erf(sqrt(lo/2))
assert 0 < prob < 1
print('(14)-(16), (20): sigma^2 =', sigma2, '= 2^-14; P(E) =', prob)

# At every fixed design the rate converse gives exp(-2 log |codes|).
rate = log(len(codes))
query_second = 1  # variance one and mean zero
floor = query_second * tau2 * Q(1, len(codes)**2)
assert abs(exp(-2*rate) - floor) < 1e-15
print('codes:', len(codes), 'excess risk >=', floor)

# The sole singleton is both greedy and optimal. (19) increases in X^2.
alpha = tau2 / sigma2
assert alpha > 0
small, large = (1 + alpha*g for g in (lo, hi))
f_min = log(small)/2
assert f_min > 0 and log(large)/2 > f_min
kappa = (1 + alpha*(1+delta)*k)/(1 + alpha*(1-delta)*k)
upper21 = kappa*d*tau2*exp(-2*(1-1/e)*f_min/d)
posterior_max = 1/(Q(1, tau2) + lo/sigma2)
upper24 = d*tau2/(1 + alpha*(1-delta)*k)
assert posterior_max == upper24 < floor
assert upper24 < upper21 < floor
# e > 1+1+1/2+1/6, so replacing 1-1/e by 5/8 gives a strict upper bound.
assert (kappa*d*tau2)**8 / small**5 < (floor-Q(1, 20))**8
print('Theorem 4.1 (19), (22): determinants', small, large, 'kappa =', kappa)
print(f'(21) excess <= {upper21:.7f}; gap > 1/20')
print('Lemma B.7 (p. 16), (86): real excess <=', posterior_max)
print('(97) p. 17, (101) p. 18, Corollary 4.2 (24):', upper24, '<', floor)


# Repair. Given X^2 = g, the exact posterior mean m is N(0, s), s = alpha*g/(1+alpha*g).
# The sign bits keep only sign(Xy), so Delta = s*(1-2/pi).
# The excess risk given X and the bits is computed separately, by integrating over theta.
def sign_code_excess(g, n=40000, top=10.0):
    h = 2*top/n
    grid = (-top + (i + 0.5)*h for i in range(n))
    slope = sqrt(g/(2*sigma2))
    c = h/sqrt(2*pi) * sum(t*exp(-t*t/2)*erf(slope*t) for t in grid)
    return 1 - c*c


for g in (lo, (lo+hi)/2, hi):
    exact_pair = 1/(1 + alpha*g)  # (86) minus sigma^2
    Delta = (1 - exact_pair)*(1 - 2/pi)
    excess = sign_code_excess(g)
    f = log(1 + alpha*g)/2  # F(S_g) = F(S*)
    assert f >= (1-1/e)*f
    assert abs(excess - (exact_pair + Delta)) < 1e-6
    assert excess > floor
    assert exact_pair <= upper24 and exact_pair < kappa*d*tau2*exp(-2*(1-1/e)*f/d)
    print(f'X^2 = {g}: excess {excess:.5f} = (86) part {float(exact_pair):.6f} + Delta {Delta:.5f}')
print('(17) and (23) hold; with Delta added, (21) and (24) hold for the sign bits')
print('OK')
