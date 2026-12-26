from decimal import Decimal, localcontext, ROUND_CEILING
from fractions import Fraction as F
from math import comb

m = 2**17
h = m // 2
S = m + 2
K, gamma, eps, delta, alpha = 2, F(1, 2), F(1, 5), F(1, 2), F(1, 6)
c1, c2 = 4, 2
assert m == 131072 and h == 65536 and m % 2 == 0
assert 0 < gamma < 1 and 0 < eps < 1 / (1 - gamma)
assert 0 < delta < 1 and 0 < alpha < 1 and K >= 1
assert comb(m, h) > 0 and S > 0
# All rows are either a uniform distribution or a point mass; rewards are indicators.
assert m * F(1, m) == 1 and F(1, m) > 0
assert all(0 <= r <= 1 for r in (0, 1))
scale1 = 1 / ((1-gamma)**4 * (1-alpha)**2 * eps**2)
scale2 = 1 / ((1-gamma)**2 * (1-gamma**K)**2 * alpha**2 * eps**2)
assert scale1 == 576 and scale2 == 6400
arg1 = int(K*S/delta)
arg2 = int(4*S/delta)
with localcontext() as ctx:
    ctx.prec = 60
    n1_real = Decimal(c1 * scale1.numerator) / Decimal(scale1.denominator) * Decimal(arg1).ln()
    n2_real = Decimal(c2 * scale2.numerator) / Decimal(scale2.denominator) * Decimal(arg2).ln()
    n1 = int(n1_real.to_integral_value(rounding=ROUND_CEILING))
    n2 = int(n2_real.to_integral_value(rounding=ROUND_CEILING))
assert (arg1, arg2, n1, n2) == (524296, 1048592, 30344, 177446)
assert n1 + 1 < h and n2 > 0
true = gamma * F(h, m)
learned = gamma
err = learned - true
assert (true, learned, err, err-eps) == (F(1,4), F(1,2), F(1,4), F(1,20))
assert err > eps and 0 < 1-delta
# A support-containing action has expectation 1 empirically and h/m truly.
action_pairing = 1 - F(h, m)
max_pairing = F(1) - F(1)
assert action_pairing == F(1,2) and max_pairing == 0
# For k >= 17, p(k)=144k(k+3)+1 satisfies p(k+1)<2p(k).
def p(k): return 144*k*(k+3)+1
assert p(17) == 48961 and p(17) < 2**16
# 2p(k)-p(k+1)=144(k^2+k-4)+1, positive for k >= 17.
assert 2*p(17)-p(18) == 144*(17**2+17-4)+1 > 0
assert Decimal(2).ln() < 1
print('Theorem 5.1 p. 8; Assumption 5.1; equation (50) p. 36')
print(f'm={m}, h={h}; K={K}, gamma={gamma}, epsilon={eps}, delta={delta}, alpha={alpha}')
print(f'N1=ceil(2304 log({arg1}))={n1}; N2=ceil(12800 log({arg2}))={n2}')
print(f'true={true}; learned={learned}; error={err}; gap={err-eps}; success=0; required={1-delta}')
print(f'action reward pairing={action_pairing}; maximum reward pairing={max_pairing}')
print(f'family: 576, 144, 17, {p(17)}, {2**16}; m=2^k')
print('OK')
