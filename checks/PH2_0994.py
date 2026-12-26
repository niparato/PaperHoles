from fractions import Fraction as Q
from math import sqrt

# f has Hessian diag(0,1,2,2); the graph direction is d.
h = (Q(0), Q(1), Q(2), Q(2))
d = (Q(1), Q(1, 10), Q(0), Q(0))
dot = lambda a, b: sum((x*y for x, y in zip(a, b)), Q(0))
g = dot(d, d)
curvature = sum((a*x*x for a, x in zip(h, d)), Q(0))
mu = curvature/g
proj_sq = d[1]**2/g
epsilon = 1 - sqrt(float(proj_sq))
gap = sorted(h[1:])[4-1-1] - min(h[1:])  # ascending normal eigenvalues, lambda_3
bound = Q(1) + gap*(1-proj_sq)
assert h == (0, 1, 2, 2) and min(h[1:]) == 1
assert all(x >= 1 for x in h[1:])  # MB and PL for this quadratic
assert all(x*x >= x for x in h)  # PL with constant 1
assert g > 0 and curvature > 0 and 0 < proj_sq < 1 and gap > 0
assert mu < 1 and mu < bound
# Every normal eigenvalue above the smallest one gives the same gap, so any reading with a positive gap gives 1.
assert {x - min(h[1:]) for x in h[1:] if x > min(h[1:])} == {gap}
# Descending order: there are k <= n-1 normal eigenvalues and the last m of them equal the smallest one,
# so lambda_{n-m} is the smallest one itself or undefined.
gap_descending = sorted(h[1:], reverse=True)[4-1-1] - min(h[1:])
assert gap_descending == 0
for n in range(2, 30):
    for k in range(1, n):
        for m in range(1, k+1):
            descending = ['larger']*(k-m) + ['smallest']*m
            assert n-m > k or descending[n-m-1] == 'smallest'
# The intersection of span(e1) and span(d) is zero, hence clean.
assert d[1] != 0
# The normal-space restriction cannot bound the graph's unit tangent.
assert curvature/g < min(h[1:])
for name, value in [('G', g), ('F coefficient', curvature/2), ('projection squared', proj_sq), ('epsilon', epsilon), ('gap', gap), ('gap in descending order', gap_descending), ('mu_F', mu), ('claimed bound', bound), ('shortfall', bound-mu), ('graph curvature', curvature/g), ('normal lower bound', min(h[1:]))]:
    print(f'{name} = {value}')
print('OK')
