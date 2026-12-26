from fractions import Fraction as F
from math import comb

# Exponents in base m, valid for every m > 1.
a, b, alpha, delta = 6, 5, 4, F(1, 5)
threshold = a * (1 - delta)
p_exp = F(-2 * a, alpha - 1)
q_upper_exp = 2 * (b - a)
claimed = a * delta**2 * alpha / 2
gap = 2 * F(2, 3) - 1
assert 0 < delta < 1 and threshold < b < a and alpha <= 4**b
assert gap > 0 and -q_upper_exp > claimed > 0
print('Theorem 4, Definition 2, p. 3; Definition 15, p. 9')
print('n, beta exponents:', a, b, 'alpha:', alpha, 'delta:', delta)
print('threshold:', threshold, 'p:', p_exp, 'q upper:', q_upper_exp)
print('s+1 >', gap, 'times m to', -q_upper_exp, 'vs exponent', claimed)

gamma = F(alpha - 1, 2) * F(a - b, a)
# The smallest nonconstant clique indicator tests one edge.
l = next(i for i in range(3) if comb(i, 2))
left = F(2 * l**2, alpha - 1)
right = 2 * gamma**2 / (alpha - 1)
assert left > right and gamma > 0
print('p. 18: gamma, minimum l, exponents:', gamma, l, left, right)

# For the disjoint-edge OR, mean = 4(1-m^-b)/(1-m^-a).
count_exp = -q_upper_exp
assert 0 < count_exp < a and 8 <= 4**(a - count_exp)
assert 4 * (1 - F(1, 4**b)) > 3
assert p_exp + count_exp < 0 and 4 * F(4)**(p_exp + count_exp) < F(1, 3)
print('mean limit:', 4, 'negative bound: 4 times m to', p_exp + count_exp)
for m in (4, 5, 10, 100):
    n, beta = m**a, m**b
    assert alpha <= beta < n and beta**delta.denominator > n**(delta.denominator - delta.numerator)
    p = F(m)**p_exp.numerator
    assert p**(alpha - 1) == F(1, n**2)
    q = F(comb(beta, 2), comb(n, 2))
    assert 0 < q < F(beta, n)**2 == F(m)**q_upper_exp
    assert gap / q > F(m**2, 3)
    k = 4 * m**count_exp
    assert 2 * k <= n and k - 1 > gap / q - 1
    joint = F(comb(beta, 4), comb(n, 4))
    mean = k * q
    var = mean + k * (k - 1) * joint - mean**2
    assert joint < q**2 and 0 <= var <= mean
    assert var / mean**2 <= 1 / mean < F(1, 3)
    assert k * p == F(4, m**2) < F(1, 3)
    print('m, p, q, mean, variance:', m, p, q, mean, var)
print('OK')
