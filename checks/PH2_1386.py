from fractions import Fraction
from math import isqrt, log, sqrt

# A finite member of the family, and the exact algebra for its general form.
k = 16
T = k**4
alpha = 5
sigma = 1
delta = Fraction(isqrt(k), 2*k*k)  # (1/2)*sqrt(k/T), for this square k
assert isqrt(k)**2 == k
means = [[delta if i == j else Fraction(0) for i in range(k)] for j in range(k)]
assert T >= k and alpha >= 5 and sigma == 1
assert all(0 <= x <= 1 for row in means for x in row)
# Every mean is constant in the trigger count; the printed definitions exclude n=-1.
gammas = [[x-x for x in row] for row in means]
assert all(g <= 0 for row in gammas for g in row)
V = max(abs(g) for row in gammas for g in row) * (T-1)
L = max(abs(g) for row in gammas for g in row)
assert V == L == 0
# Pigeonhole, Gaussian KL chain rule, and Pinsker: TV <= sqrt(KL/2).
kl = delta**2 * Fraction(T, k) / 2
tv = Fraction(1, 4)
assert kl == Fraction(1, 8) and tv**2 == kl/2
lower = delta*T*(1-tv-Fraction(1,k))
assert lower == 352
rootT = isqrt(T)
assert rootT**2 == T
proof_left = isqrt(k*T)
proof_right = rootT
assert proof_left**2 == k*T and proof_left > proof_right
print('k =', k, ', T =', T, ', alpha =', alpha)
print('Delta =', delta, ', KL <=', kl, ', TV <=', tv)
print('regret >=', lower)
print('theorem expression = 16 sqrt(log 65536) + 256, about', round(k*sqrt(log(T))+rootT, 2))
print('proof inequality:', proof_left, '>', proof_right)
# Count the initial change from the maximum mean (index -1) in both variation measures.
for row in means:
    change = max(abs(x - max(row)) for x in row)
    assert V + change == max(L, change) == delta

# Powers of k in the single-clique bound, ignoring logarithms.
t = 4  # T = k**t
d = Fraction(1 - t, 2)  # Delta
last = (d + 2*t)/3
assert max(1, 1+d, 2+d, Fraction(t, 2)) < last < d+t
assert last == Fraction(13, 6) and d+t == Fraction(5, 2)
print('With initial change: upper exponent', last, '< lower exponent', d+t)
print('OK')
