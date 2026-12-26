from fractions import Fraction as F
from itertools import product
from math import e, isqrt, log, log2, sqrt

print('Theorems 4.7, 4.9; Assumptions 4.1, 4.2; (7) p. 17, (19) p. 23')
n, c, delta = 2**84, 2, F(1, 4)
N = 8*n
assert n > 0 and 0 < delta < 1 and 0 < F(1, N) <= F(N, N) <= 1
signs = (-1, 1)
w = v = (1, 1)
R = M = E = V = A = B = C = mu = Lambda = 1
assert len(w) == len(v) == c and max(map(abs, w)) <= Lambda and max(map(abs, v)) <= V
# After i binary digits the largest numerator is 2^i-1.
# The two next digits give disjoint even/odd codes and preserve the bound.
# Check the binary recursion locally: from a prefix numerator P and
# denominator D, the new gap D'-P' is 2*(D-P)-bit, still at least 1.
for b in signs:
    bit = (1+b)//2
    assert 0 <= bit <= 1 and 2*1-bit >= 1
    for parity in (0, 1):
        prefix, digit = divmod(2*parity+bit, 2)
        assert prefix == parity and 2*digit-1 == b
    assert abs(b) <= B and abs(b) <= A
    assert all(abs(weight*b) <= E for weight in w)
assert Lambda*A <= E and F(N, N) <= R and C >= 1

def clip(x):
    return min(1, max(0, x))

def h(y, b):
    return sum(vj*clip(F(1-y*wj*b, 2)) for wj, vj in zip(w, v))/F(c)

def rank(pos, neg):
    return sum(clip(F(2-wj*(pos-neg), 4)) for wj in w)/F(c)

assert F(V, 2) <= mu and 2*F(1, 4) <= mu and M >= 1
for a, b in product(signs, repeat=2):
    assert 0 <= h(a, b) <= M and 0 <= rank(a, b) <= M
assert all(h(y, y) == 0 for y in signs) and rank(1, -1) == 0
p = [F(N//2, N)]*c
q = sum(p)
s = n*min(min(p), 1-max(p))
assert s.denominator == 1 and s > 0
s = int(s)
unseen = 1-F(n, N//2)
H = (1-F(n, N))*min(h(y, -y) for y in signs)
K = q*unseen**2*rank(-1, 1)
# Probability of missing a sign: 2*(1/2)^n, bounded without expanding it.
assert p[0] == 1-p[0] and n >= 4 and 1-2*p[0]**4 > delta
print('p, q, s0, unseen, H, ranking:', p[0], q, s, unseen, H, K)

# e < 4, so log2(4 e t^2 c^2 mu^2) < L; ln(2) < 1.
root = isqrt(n)
k = root.bit_length()-1
L = (16*n*n*c*c*mu**2).bit_length()
assert root == 2**k and root**2 == n and n == 2*s
assert 1 < M*isqrt(s)//(mu*E) and M*root <= mu*E*2**k
assert 16*n*n*c*c*mu**2 < 2**L
# log2(2/delta) <= 3; ln(8c/delta) <= 6.
assert 2/delta <= 2**3 and 8*c/delta <= 2**6
assert F(3, 2) <= 2**2 and 6 <= 3**2
factor = 1+L**2*k
h_upper = F(3*M*2+24*M+192*mu*V*Lambda*A*factor, root)
# sqrt(n/s)=sqrt(2) < 2; the two sqrt(2) factors multiply to 2.
r_upper = F(48*M*q+44*M*q*3+768*q*mu*Lambda*A*factor, root)
limit = F('0.001')
print(f'n=2^{2*k}, sqrt(n)=2^{k}, log bound {L}, factor {factor}')
print('16 24 192 22 384; scaled ranking coefficients 48 44 768')
print('log arguments', 2/delta, 8*c/delta)

def factor_at(t):
    return 1 + log2(4*e*t**2*c**2*mu**2)*log(M*sqrt(t)/(mu*E))

h_term = (3*M*sqrt(log(2/delta)/2)+24*M+192*mu*V*Lambda*A*factor_at(n))/root
r_term = (24*sqrt(2)*M*q+22*M*q*sqrt(log(8*c/delta))
          +384*sqrt(2)*q*mu*Lambda*A*factor_at(s))/sqrt(s)
assert 0 < h_term < h_upper and 0 < r_term < r_upper
print('remainders', h_term, r_term)
# ln(2) > 1/2 by integrating 1/x on [1,2].
assert F(N, 2) > 2*n
print('Hoeffding', sqrt((N*log(2)-log(delta))/(2*n)))
print(h_upper, r_upper, '< 0.001')
assert h_upper <= r_upper < limit < min(H, K)

for m, scale in ((n, 1), (s, 2)):
    assert m <= N//2
    choices = signs if scale == 1 else [a-b for a, b in product(signs, repeat=2)]
    values = [max(sum(eps)*b for b in choices) for eps in product(signs, repeat=c)]
    lower = F(m*sum(values), len(values)*m*c)
    column_variance_bound = m*max(b*b for b in choices)
    fixed_sq = F(c**2*Lambda**2*column_variance_bound, (m*c)**2)
    assert fixed_sq == F(scale**2, m)
    claimed_sq = F((scale*Lambda*A)**2, m*c)
    assert lower**2 > fixed_sq >= claimed_sq
    print('adaptive', lower, 'fixed upper squared', fixed_sq, 'claimed squared', claimed_sq)
print('OK')
