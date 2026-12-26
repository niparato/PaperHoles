from decimal import Decimal, getcontext
from fractions import Fraction as Q
from math import comb

getcontext().prec = 50
eps = Q(1, 4)
assert 0 < eps < Q(1, 2)
true, false = Q(1, 2) + eps, Q(1, 2) - eps
assert (true, false) == (Q(3, 4), Q(1, 4))
scale = 100 / eps**2
assert scale.denominator == 1
delta = Decimal(scale.numerator) * Decimal(eps.denominator).ln()
k = 2219
N = 4**(2 * (k + 1))
b = k*N + 2 - k
# B = {b_1,...,b_b}; the private index k-1+j is injective
# and outside the common prefix. The t_i distinguish the groups.
assert k - 1 < k <= k - 1 + N <= b
c = k - 1 + 1
f = c + 1
m, n = k + b, 2 + k*N
assert m == n and m > b > f > k > delta
assert N + 1 > 2  # frequency of each t_i
# S and B partition the universe. Without S a pair covers at most
# two targets; with S but without B it covers at most c points of B.
assert 2 < k and c < b
opt = 2
print('Theorem B.2 (13), Lemma B.3 (14), p. 17; Algorithm 4 lines 5-6, 14')
print('Lemma B.7 p. 18; (21), (22) p. 19')
print(f'100/eps^2 = {scale}, Delta = {delta:.6f}, k = {k}, f = {f}')

# Independent Bernoulli bits: exact strict-majority probability.
p = sum(comb(f, r) * false**r * (1-false)**(f-r)
        for r in range(f//2 + 1, f+1))
q = false**f
assert 0 < q <= p < 1
x = N*q
assert x == 4**f and x > k
# (1-p)^N <= exp(-Nq) <= 1/(1+Nq).
lower = k * (1 - 1/(1+x))
assert lower > k-1
power = 10
small = eps**power
lemma = opt * small
rhs = opt * (1 + Decimal(small.numerator)/small.denominator + delta.ln())
assert k-1 > rhs and k-1-rhs > 2200
print(f'Nq = 4^{f}, expected false positives > {k-1}')
print(f'(13) RHS = {rhs:.6f}, gap > 2200')
# In (22) all false sets have size f. The two terms are
# k exp(-f/8) and b exp(-b/8). For s >= k > 8, s exp(-s/8)
# decreases, and exp(-k/8) < 2^(-floor(k/8)).
rate = 2*eps**2
assert rate == Q(1, 8) and k*rate > 1
middle_upper = opt*k*Q(1, 2)**int(k*rate)
assert middle_upper < lemma < lower
print(f'(22) middle < (14) RHS = {opt} * 4^(-{power}) = {lemma}')
print('OK')
