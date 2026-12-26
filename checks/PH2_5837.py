from fractions import Fraction as F
from itertools import product


def all_zero(n):
    draws = list(product((0, 1), repeat=n))
    return F(sum(not any(bits) for bits in draws), len(draws))


# Count consecutive all-zero triples; use four fresh bits for the answer.
r = all_zero(3)
answer = all_zero(4)
threshold = F(7, 8)
tolerance = F(1, 4)
delta = F('0.01')
target = 1 - delta
assert 0 < r < 1 and 1 - r == F(7, 8)
assert 0 < answer == F(1, 16)
assert threshold < target <= 1


def tail(k):
    return (1 - r) * r**k / (1 - r)


assert tail(0) == 1
# If q is positive, (q, 1-h) lies in this rectangle. Check its corners.
worst = max(abs(q - nh) for q in (0, answer) for nh in (0, 1 - threshold))
assert worst == F(1, 8) < tolerance
print('Definition 23, Theorem 24 (p. 12); Definition 6 (p. 5)')
print('ratio, stop, threshold, answer, total:', r, 1-r, threshold, answer, tail(0))
print('calibration:', worst, '<', tolerance)

# A deterministic single transition from running to halted. The last
# depth represents all later times since every leaf has halted.
levels = [[(F(1), False)], [(F(1), True)]]
h_t = [sum(w for w, halted in level if halted) for level in levels]
h = h_t[-1]
assert h >= target
k = next(t for t, mass in enumerate(h_t) if mass > threshold)
outputs = {'halts': F(0), 'does not halt': F(0), 'abstain': F(0)}
for t, mass in enumerate(h_t):
    weight = tail(t) if t == len(levels)-1 else (1-r)*r**t
    negative = answer if mass > threshold else 0
    outputs['does not halt'] += weight * negative
    outputs['abstain'] += weight * (1-negative)
p, q, abstain = outputs.values()
assert sum(outputs.values()) == 1
assert not p or abs(p-h) <= tolerance
assert not q or abs(q-(1-h)) <= tolerance
assert k == 1 and q == answer*tail(k) == F(1, 128)
assert p == 0 and abstain == 1-q == F(127, 128) < 1
print('one step:', h_t, 'k =', k, 'p, q, abstention:', p, q, abstain)

# Algorithm 7 counts both possible outputs as zero on arm 2.
arm1 = all_zero(1)
arm2 = sum(prob for label, prob in outputs.items() if label == 'halts')
assert arm1 > arm2 == 0
lower_h = 1-delta if arm1 > arm2 else 0
assert lower_h >= target > threshold
# For any finite first crossing the same geometric tail applies.
for t in range(100):
    assert tail(t) - tail(t+1) == (1-r)*r**t
    gap = answer*tail(t)
    assert 0 < gap <= answer and 1-arm2-gap < 1
upper_q = 1-target+tolerance
lower_abstain = 1-arm2-upper_q
assert upper_q == F('0.26') and lower_abstain == F('0.74')
print('Algorithm 7 (p. 20), Lemma 32 (p. 21): arms', arm1, arm2)
for name, value in [('h >=', lower_h), ('q <=', upper_q), ('abstention >=', lower_abstain)]:
    print(name, f'{float(value):.2f}')
print('OK')
