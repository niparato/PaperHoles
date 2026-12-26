from decimal import Decimal
from fractions import Fraction as F
from itertools import product
from math import comb


b = 32
eps = delta = F(1, b)
hat_eps = F(1, 2)
assert 0 < hat_eps < 1 and 0 < eps == delta < 1
print('C.7 pp. 17, 18; (15); B.2, C.6, C.8')
print('b, epsilon, delta, hat epsilon:', b, eps, delta, hat_eps)

# Condition on the bucket of y and enumerate the bucket of x.
for k in range(b):
    w = [1 if i == k else -1 for i in range(b)]
    assert sum(map(abs, w)) <= b and w[k] == 1
    collision = F(sum(z != -1 for z in w), b)
    assert collision <= eps
print('norm, off-target error:', sum(map(abs, w)), collision)

# Raise the entropy bound to an integer power before comparing.
r, t = 16, 8
ratio = F(r**r * t**r, (r-1)**(r-1) * (t-1)**(r-r//t))
assert r % t == 0 and ratio < 2**(r-1)
entropy = (Decimal(ratio.numerator) / ratio.denominator).ln() / Decimal(2).ln() / r
print('binary entropy at', F(1,r), 'plus that at', F(1,t), f'= {entropy:.6f} (rounded)')
q = F(1, r)
loss = (1-q)/t
assert loss > eps
print('coverage below', q, 'mean loss above', loss)


def ball(m, radius):
    return sum(comb(m, j) for j in range(radius+1))


def check(n):
    m = n//2
    hard = 2**m
    easy = (2**(n-m)-1)*2**m
    assert easy + hard == 2**n and 2**n-m > 1
    assert F(hard, hard+easy) <= delta
    assert 2**(b.bit_length()-1) == b and (b.bit_length()-1)**2 <= n
    covered = F(ball(m, m//r)*ball(m, m//t), hard)
    assert covered**r <= ratio**m / 2**(m*r) < F(1, 2**m) <= q**r
    assert (1-covered)/t > loss

    # Exhaust the local gate inputs, including all possible prefix sums.
    for a in range(n-m+1):
        for x, y in product(range(2), repeat=2):
            for diff in (x-y, y-x):
                assert ((n+1)*diff+a >= n+2) == (diff == 1 and a > 0)
        # Only zero vs positive matters for the sum of the other bits.
        for v, x, others in product(range(2), range(2), (0, 1, n-1)):
            fires = a+v+1-x+others <= 0
            assert fires == (a == v == 0 and x == 1 and others == 0)
    for a, equal, unit, v in product(range(2), repeat=4):
        label = (1 if equal else -1) if a else (2*v-1 if unit else 1)
        negative = (a and not equal) or (not a and unit and not v)
        assert (1 if not negative else -1) == label and label in (-1, 1)
    gates = 2*n+m+1
    assert gates <= 3*n
    print('n, m, D strictly above, gates:', n, m, F(m,r), gates)


for n in (128, 129, 2*r*b, 2*r*b**2):
    check(n)
    if n >= 2*r*b:
        power = 1 if n == 2*r*b else 2
        assert n//2 >= r*b**power  # D > m/r >= A^power
        assert n//2 > b**power  # VC^(1/power) > A
        print('separation power, VC exponent:', power, F(1,power))
print('OK')
