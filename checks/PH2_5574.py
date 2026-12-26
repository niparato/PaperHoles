from fractions import Fraction as F
from itertools import combinations

clients = [(a, c, b) for a, c in [(2, 2), (4, -1)] for b in (3, -3)]
lam, beta, eps = F(1, 2), 1, 1
L = 4
origin = (0, 0)


def mean(vectors):
    return tuple(F(sum(col), len(col)) for col in zip(*vectors))


def gradients(point):
    x, y = point
    return [(a*x + c, y + b) for a, c, b in clients]


# Each loss is a positive weighted sum of squares, with diagonal Hessian.
for a, c, b in clients:
    assert 0 < min(a, 1) <= max(a, 1) <= L
    x, y = -F(c, a), -b
    assert F(a, 2)*(x + F(c, a))**2 + F(1, 2)*(y + b)**2 == 0

raw = gradients(origin)
ref = mean(raw)
assert ref == (F(1, 2), 0)
assert lam > 0 and beta > 0 and eps > 0
# One round, expressing displacements in units of eta = 1/(8 sqrt(T)).
assert 0 < F(1, 8) <= F(1, L)  # maximum over T >= 1
squared_lam = F(1, 6)
assert squared_lam > 0
steps = []
hinges = []
for (a, c, b), (g, h) in zip(clients, raw):
    d = g - ref[0]
    assert d != 0
    alignment_derivative = lam*a*F(d, abs(d))
    assert 2*squared_lam*a*d == alignment_derivative
    distance = abs(h - ref[1])
    assert distance == 3 and distance > eps
    hinges.append(beta*max(0, eps - distance))
    steps.append((-(g + alignment_derivative), -h))  # inactive hinge

assert mean(steps) == origin
assert mean(gradients(origin)) == ref  # broadcast unchanged at the fixed point
regularized = [(-dx, -dy) for dx, dy in steps]
assert regularized == [(3, 3), (3, -3), (-3, 3), (-3, -3)]
penalty = mean([(u-g, v-h) for (u, v), (g, h) in zip(regularized, raw)])
assert penalty == (-F(1, 2), 0)
assert all(v == 0 for v in hinges)
assert all(v**2 == 0 for v in hinges)
print('Squared penalties: same gradients with lambda =', squared_lam)
# The fixed point makes the minimum over any horizon equal to this value.
lhs = sum(v*v for v in ref)
sum_lhs = sum(sum(col)**2 for col in zip(*raw))
assert lhs == F(1, 4) > 0 and sum_lhs == 4
pair_gap = min(abs(h - k) for (_, h), (_, k) in combinations(raw, 2))
assert pair_gap == 0 < eps
print('Section 4.4, Theorem 4.1 (16), Appendix B.3 p. 22')
print('Task gradients:', raw, 'mean:', *ref)
print('(12) gradients:', regularized, 'mean:', *mean(regularized))
print('Mean penalty gradient:', *penalty)
print('Squared norms, mean and sum:', lhs, sum_lhs)
print('Proposition 4.2 (15), Appendix B.2 p. 21: hinges', hinges, 'minimum gap', pair_gap)
print('OK')
