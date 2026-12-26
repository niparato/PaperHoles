from fractions import Fraction as F
from math import sqrt

c1, c2, p = F(2, 5), F(9, 20), F(4, 63)
assert 0 < p < 1 and 0 < c1 <= c2
# Gaussian integration: E exp(-3 Z^2/2) = (1+3 Var Z)^(-1/2).
def value(m):
    return sqrt(m / (m + 3)) if m else 0
assert value(1) == 0.5 and value(2) > value(1)
# v'(1)=3/16 and v''(m)<0 for m>0. The tangent net of
# cost decreases for m>=1, while the zero-sample value is zero.
slope = F(3, 16)
assert slope < c1
opt = F(1, 2) - c1
assert opt > 0
# Honest squared difference has expectation 2.
difference_second_moment = 2
pay1 = 3*c1 - c1*difference_second_moment
pay2 = p * (3*c2 - c2*difference_second_moment)
assert pay1 == c1 and pay2 == p*c2
assert 3*c1 > 0 and 3*c2 > 0
buyer_value = F(1, 2)
price = pay1 + pay2
w = buyer_value - c1 - p*c2
bound = opt - (c2-c1)
gap = w-bound
assert buyer_value-price == w and w > bound
# Prior posterior variance V=T/(1+nT); the optimal conditional
# squared prediction loss is 1+V. At T=infinity, the positive
# part of payment minus cost is <= c*(2-n-1/n) for n>=1.
for n in range(1, 100):
    # The limiting expression is -(n-1)^2/n, for every n>=1.
    assert 2 - n - F(1, n) == -F((n-1)**2, n)
    for T in (1, 10, 100):
        posterior = F(T, 1+n*T)
        loss = 1 + posterior
        payment_bound = max(F(0), 3-loss)
        assert payment_bound - n <= max(F(0), 2-F(1,n))-n + F(1,n)-posterior
# At n=0, conditional prediction loss tends to infinity; at n>=2
# even the maximum positive payment, 3c, cannot beat arbitrarily
# large costs, and the limiting expression above is nonpositive.
assert max(0, 3-(1+10)) == 0
assert 2-2-F(1, 2) < 0
# In non-audit outcomes the proof's claimed cost bound fails.
actual = c1
proof_bound = c1*(1-1)+c2
assert actual < proof_bound and 1-p > 0
for name, x in [('c1',c1),('c2',c2),('p',p),('no audit',1-p),('OPT',opt),('pay1',pay1),('pay2',pay2),('buyer value',buyer_value),('price',price),('W',w),('bound',bound),('gap',gap),('proof actual',actual),('proof bound',proof_bound),('tangent slope',slope)]:
    print(name, '=', x)
print('Theorem 3.2 p. 6; proof p. 16; 1/10 1/14 1/20 3/140 2/5 9/20 4/63 59/63 1/35')
print('OK')
