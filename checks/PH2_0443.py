import math
from fractions import Fraction

# Exact walk thresholds for the illustrative member of the infinite family.
n = 10**100 + 1
k = (n + 1) // 2
m = 231
p = Fraction(1, 4)
def ceiling_log3(x):
    a, power = 0, 1
    while power < x:
        a += 1
        power *= 3
    assert 3**(a-1) < x <= 3**a
    return a
A, B, C, F = map(ceiling_log3, (n*m, 2*n, 2*n*k, 4*n*n))
assert n % 2 and 2*k-1 == n and 0 < p < Fraction(1,2)
assert m - 1 < math.log(n) <= m
# Union bounds on screening, incorrect certificates, and fallback errors.
assert Fraction(n, 3**A) <= Fraction(1, m)
assert Fraction(1, 3**B) <= Fraction(1, 2*n)
assert Fraction(k, 3**C) <= Fraction(1, 2*n)
assert Fraction(n, 3**ceiling_log3(4*n*n)) + Fraction(k, 3**ceiling_log3(4*n*k)) <= Fraction(1, 2*n)
U = 2*(n*A + k*B + Fraction(k*C, m) + (Fraction(1,m)+Fraction(1,2*n))*n*F)
D = float(1-2*p)*math.log(3)
ratio = float(U/n)*D/math.log(n*k)
assert ratio < 0.773
print('p = 1/4; n = 10^100 + 1; m = 231')
print('A, B, C, F =', A, B, C, F)
print('finite upper-bound ratio = about', format(ratio, '.4f'))
print('asymptotic coefficients: upper 3/2, claimed lower 2, ratio 3/4')
print('OK')
