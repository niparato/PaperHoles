from fractions import Fraction as F
from decimal import Decimal, getcontext
from math import comb

getcontext().prec = 100
D = lambda x: Decimal(x.numerator) / Decimal(x.denominator)
log = lambda x: D(x).ln()
zero = [F(2, 3), F(1, 6), F(1, 6)]
one = [F(1, 6), F(1, 6), F(2, 3)]
eta = delta = F(1, 6)
tau = log(F(4))
assert sum(zero) == sum(one) == 1
assert min(zero + one) == eta
assert [one[i] / zero[i] for i in range(3)] == [F(1, 4), F(1), F(4)]
# Bhattacharyya coefficient, exactly: each square root is rational.
assert F(1, 3) + F(1, 6) + F(1, 3) == 1 - delta
assert all(zero[i] * one[i] == x*x for i, x in enumerate([F(1, 3), F(1, 6), F(1, 3)]))
k = 40
threshold = (log(F(5)) * (D(F(5)) - D(F(1, 5))) / (8 * (tau * D(eta * (1-eta)))**2)).ln() / (-log(1-delta))
assert threshold < k
z = F(1, 4**42)
p = z / (1+z)
q = z / (4+z)
assert p == F(1, 4**42+1) and q == F(1, 4**43+1)
# Convolution under outcome 1, grouped by the exponent of 4.
dist = {0: F(1)}
for _ in range(k):
    nd = {}
    for e, prob in dist.items():
        for step, w in zip((-1, 0, 1), one):
            nd[e+step] = nd.get(e+step, F(0)) + prob*w
    dist = nd
assert len(dist) == 81 and sum(dist.values()) == 1
power = lambda e: F(4**e) if e >= 0 else F(1, 4**(-e))
ratio = sum(w * (1+z*power(e))/(4+z*power(e)) for e, w in dist.items())
assert z*power(k) == F(1, 16) and ratio <= F(17, 65)
m = p * ratio
gain = -(1-D(3*p/4)).ln() - D(m)*tau
assert tau < D(F(7, 5)) and gain > D(p*F(499, 1300)) > 0
# Section 6.1: the final agent follows after at least k signals iff scored.
stop = F(3, 4)
scored = 1 - sum(stop * (1-stop)**n for n in range(k))
exact_k = stop * (1-stop)**k / scored
assert scored == F(1, 4**40) and exact_k == F(3, 4)
# For all later stops (1+zU)/(4+zU) <= 1, so m <= p.
base = (p-q) / (p*(1-q))
fixed = base - F(17, 65)*F(7, 5)
tail = base - F(7, 5)
assert fixed == F(499, 1300) and tail == -F(13, 20)
bound = exact_k*fixed + (1-exact_k)*tail
assert bound == F(163, 1300) and scored*p*bound > 0
print('Section 6.1: scored with probability 4^-40; tail gain/p >', tail,
      '; overall gain/p > 4^-40 times', bound)
kl = D(p)*log(p/q) + D(1-p)*log((1-p)/(1-q))
lower = 2*(D(eta*(1-eta))*tau)**2
assert kl < lower and p < eta*(1-eta)
print('k = 40; exponents = 81; z = 4^-42; p = 1/(4^42+1); q = 1/(4^43+1)')
print('threshold about', round(threshold, 4))
print('gain/p about', round(gain/D(p), 4))
print('m/p <= 17/65; gain/p > 499/1300; log 4 < 7/5')
print('KL about', f'{kl:.4E}', '; bound about', round(lower, 4))
print('eta(1-eta) = 5/36')
print('pages 11 30; equations 7 37; 1/16')
print('OK')
