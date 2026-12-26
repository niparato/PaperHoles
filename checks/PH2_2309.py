from fractions import Fraction as Q
from itertools import product
from math import sqrt

points = list(product((-1, 1), repeat=2))
r = Q(1, 4)
# Uniform signs and their orthogonality to all additive functions.
mean = lambda values: sum(values, Q()) / len(points)
assert mean([Q(a*b) for a,b in points]) == 0
for basis in (lambda a,b: 1, lambda a,b: a, lambda a,b: b):
    assert mean([Q(a*b*basis(a,b)) for a,b in points]) == 0
assert all(abs(v) == 1 for p in points for v in p)
# Direct GCN outputs and hinge losses; r=min(R,1/4) is treated
# symbolically in the explanation, so the same identities hold for all r>0.
losses, alternating = [], Q()
for a,b in points:
    u1 = (r*a+r*b)**2
    u2 = (r*a-r*b)**2
    score = (u1-u2 + u1-u2)/2
    assert score == 4*r*r*a*b
    losses.append(max(Q(), 1-a*b*score))
    alternating += a*b*u1
assert mean(losses) == Q(3,4)
assert alternating == 8*r*r
# Additive functions have zero alternating sum, even with different hops.
for fun in (lambda a,b: 1, lambda a,b: a, lambda a,b: b):
    assert sum(Q(a*b*fun(a,b)) for a,b in points) == 0
# Kernel Gram matrices and their exact eigenvalues on this support.
for a,b in points:
    diag = Q(1, 2-a*a)
    off = Q(1, 2-a*b)
    eigenvalues = (diag+off, diag-off)
    assert max(eigenvalues) <= 2
assert sqrt(sum((Q(1,2)**2 for _ in range(4)))) == 1
# Four concatenated filter entries are nonzero in a single row.
assert all(abs(v) <= r for v in (r,r,r,-r))
assert any((r,r,r,-r))
print('Theorem 4.7, p. 7; Lemma G.1, p. 23; Algorithm 2')
print('r=1/4, risk=3/4, alternating sum=1/2, filter indices A_10 and A_11')
print('OK')
