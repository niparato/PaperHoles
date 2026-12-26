from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from math import ceil, comb, factorial

getcontext().prec = 50

def dec(x):
    return D(x.numerator) / x.denominator


n, m, lam, delta = 10**18, 12935, F(1, 1000), F(1, 4)
eps = F(1, 10**9)
train, test = (1-eps, eps), (F(1, 2), F(1, 2))
y = (0, 1)  # same deterministic response in both laws
K = tuple(tuple(int(i == j) for j in range(2)) for i in range(2))
assert K == ((1, 0), (0, 1))
for law in train, test:
    assert min(law) > 0 and sum(law) == 1
w = tuple(t/s for t, s in zip(test, train))
B, W, sigma2, q = 1, 5*10**8, 5*10**8, 0
assert max(map(abs, y)) <= B and 0 <= q <= 1
# At q=0 the p=2 bound propagates: the left multiplier is max(w),
# the right multiplier is (p+1)W.
assert max(w) == W and max(w) <= factorial(2)*sigma2/2 and sigma2 > 0
r, g, R2 = 1, (0, 2), 2
assert F(1, 2) <= r <= 1
# Both operators are diagonal in the point basis.
s = tuple(t*K[i][i] for i, t in enumerate(test))
fH = tuple(t**r*z for t, z in zip(s, g))
assert fH == y and sum(t*z*z for t, z in zip(test, g)) == R2
gamma, Q = 0, 2
assert 0 <= gamma <= 1 and min(s) > 0
assert sum(t/d for t, d in zip(test, s)) <= Q  # strict decrease for u>0
assert sum(t/(d+lam) for t, d in zip(test, s)) == 1/(F(1, 2)+lam) < Q
T, t0 = 1, lam/2
assert T >= 1 and 0 < t0 <= lam and 0 < delta < 1
power = gamma*(1-q)+q
low = (dec(F(256*(W+sigma2), n))*dec(4/delta).ln()**2)**(D(1)/(1+power))
coef = 144*T**2*Q*lam**(-gamma)
need = dec(coef)*dec(8*n/delta).ln()
assert low <= dec(lam) <= dec(max(s)) and ceil(need) == m <= n
print('Eq. 10, 12, 13, 15, 16, 17; pp. 24, 25; Rudi et al. 2015; powers of 10: 18 -9 -3 8')
print(n, eps, lam, delta, w, 'W = sigma^2 = 5 x 10^8 =', W)
print('256 log^2', 4/delta, 'lambda minimum', f'{low:.9f}', 'maximum', max(s))
print(coef, 'log(', 8/delta, 'n ) =', f'{need:.2f}', 'm =', m)

# One nonzero eigenvalue per nonempty constant block.
def mass(count, weight=1):
    return weight*count/(weight*count+n*lam)

mu, eta = n*eps, F(3, 10**4)
assert 0 < eta < 1
exponent = mu*eta**2/3
tail = F(1, 10**12)
assert 2/dec(exponent).exp() < dec(tail)
hi = mu*(1+eta)
assert 0 < hi < n
p = mass(hi)/(mass(hi)+mass(n-hi))
cap = F(1002, 10**9)
assert p < cap < 1
# Alternating binomial expansion; terms decrease since m*cap < 1.
assert m*cap < 1
miss = (1-tail)*sum(comb(m,j)*(-cap)**j for j in range(4))
assert miss > F('0.98712') > delta
print('mean 10^9 =', mu, 'eta =', dec(eta), 'exponent', exponent, 'tail < 10^-12')
print('p <=', dec(p), '<', f'{dec(cap)*10**6:.3f}', 'x 10^-6; miss >=', dec(miss), '> 0.98712')
for count in (mu, hi):
    score = mass(count)/count
    assert score/T <= 1/(count+n*lam) <= T*score
plain, weighted = mass(mu), mass(mu, w[1])
assert plain == F(1, 1000001) < weighted == F(500, 501)
print('b block at mean:', plain, weighted)

# On a miss only the a coordinate is free in (12).
assert y[0] == 0 and w[0] > 0 and lam > 0
fit = (0, 0)
def risk(f):
    return sum(t*(z-v)**2 for t, z, v in zip(test, f, y))

assert risk(fH) == 0 and risk(fit) == F(1, 2)
lhs = dec(risk(fit)-risk(fH)).sqrt()
rhs = (64*B*(D(W)/(n*dec(lam).sqrt()) + (D(sigma2)/(n*dec(lam)**power)).sqrt())
       * dec(8/delta).ln() + 43*D(R2).sqrt()*dec(lam)**r)
assert lhs > rhs
print('64, 43; log argument', 8/delta, 'lhs', f'{lhs:.6f}', 'rhs', f'{rhs:.6f}', 'gap', f'{lhs-rhs:.6f}')

# Repair on the same example: scores from G_w, factor Q^(1-q) in the lower limit of lambda.
draw = weighted/(weighted + mass(n-mu, w[0]))
lost = 1 - weighted  # 1 minus the fitted value at b once b is among the centres
assert draw == F(1, 2) and low*Q <= dec(lam)
assert dec(test[1]*lost**2).sqrt() < rhs
print('scores from G_w at the mean count: draw of b', draw, 'root excess risk', f'{dec(test[1]*lost**2).sqrt():.6f}')
print('OK')
