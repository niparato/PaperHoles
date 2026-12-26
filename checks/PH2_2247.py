from fractions import Fraction as Q
from itertools import product

alpha, L, R, zeta = Q(1, 4), Q(1), Q(1), Q(1, 2)
base, tent = Q(1, 3), Q(2, 3)
n = 3
assert alpha > 0 and L == abs(base) + tent and R == 1 and 0 < zeta < 1
# Exact enumeration of one coordinate of an iid sample.
patterns = list(product((-1, 1), repeat=n))
means = [sum(p) * Q(1, n) for p in patterns]
prob = Q(sum(all(b == 1 for b in p) for p in patterns), len(patterns))
assert prob == Q(1, 2**n)
assert sum(means) == 0
assert all(abs(base + s * tent * m) <= L for m in means for s in (-1, 1))
# Clamping only flattens the tails, outside the closed alpha-ball.
lo, hi = -1, 1
assert lo < -alpha < alpha < hi
lower = base * lo
# On tent supports the baseline is nonnegative; the first tent is tallest.
max_height = tent * alpha / 4
assert lower == -Q(1, 3) <= -max_height
print(f'clamp limits={lo},{hi}, loss lower bound={lower}')
# Any tent interval lies inside the alpha-ball and output domain.
for k in range(1, 20):
    left, right = alpha / 2**k, alpha / 2**(k-1)
    midpoint = (left + right) / 2
    height = tent * (midpoint - left)
    assert 0 < left < midpoint < right <= alpha <= R / 2
    assert height == tent * (right - midpoint)
    assert height <= alpha / 2**k
    assert height == max_height / 2**(k-1)
emp_left, emp_right, population = base, base - tent, base
assert emp_right < 0 < emp_left
emp_min = Q(0)  # convex hull of the two calculated derivatives contains zero
pop_min = abs(population)
gradient_gap = abs(emp_right - population)
assert emp_min == 0 and pop_min - emp_min == Q(1, 3)
assert gradient_gap == Q(2, 3)
print('Proposition 5.1; Assumption 2.2; equation (15), p. 14; Theorem 4.1, Lemma 2.4, Remark 4.2')
print(f'alpha={alpha}, L={L}, R={R}, zeta={zeta}, n={n}')
print(f'slopes: base={base}, tent=+/-{tent}, empirical={emp_left},{emp_right}')
print(f'population={pop_min}, empirical minimum={emp_min}, gap={pop_min-emp_min}')
print(f'gradient difference={gradient_gap}, coordinate success probability={prob}')
print('OK')
