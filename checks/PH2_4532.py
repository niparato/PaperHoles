from fractions import Fraction as Q
from decimal import Decimal


def show(*values):
    print(*(Decimal(x.numerator) / x.denominator for x in values))


B, eps, M, N = 2, Q('0.1'), 128, 128
y = 0
tol = eps / (2 * B)
assert B > 0 and abs(y) < Q(B, 2) and eps > 0
assert M == N >= 2 * B / eps and N > 1 / eps
show(B, eps, M, N, 2 * B / eps, tol)
knots = [(Q(x), Q(p)) for x, p in [('-0.99', '0'), ('-0.96', '0.501'),
                                    ('0.96', '0.505'), ('0.99', '1')]]
segments = list(zip(knots, knots[1:]))
assert knots[0][1] == 0 and knots[-1][1] == 1
assert all(-Q(B, 2) < a < b < Q(B, 2) and p < q for (a, p), (b, q) in segments)
for point in knots:
    show(*point)


def F(z):
    for (a, p), (b, q) in segments:
        if a <= z <= b:
            return p + (q - p) * (z - a) / (b - a)
    return Q(z > knots[-1][0])


(a, lo), (b, hi) = segments[1]
z = Q('0.8')
assert a < -z < y < z < b
j = int(M * F(y))
left, right = Q(j, M), Q(j + 1, M)
assert left < lo < hi < right
show(j, left, right, z, F(y))
for threshold in (-z, z):
    assert left < F(threshold) < right and (M * F(threshold)).denominator != 1
    show(threshold, F(threshold), int(y <= threshold))

def H(t):
    return Q((M * F(t)) // 1, M)


assert H(a) == H(-z) == H(y) == H(z) == H(b) == left
assert H(y) <= H(-z) and not y <= -z
show(H(y), H(-z), int(H(y) <= H(-z)), int(y <= -z))

# Equation (2) per occupied group, before weighting by its relative size.
grid = [Q(i, N) for i in range(N + 1)]
for q in grid:
    c_minus, c_plus = (abs(int(y <= t) - q) for t in (-z, z))
    assert c_minus == q and c_plus == 1 - q
    assert c_minus + c_plus == 1 > 2 * eps
show(1, 2 * eps)

cap = Q('0.51')
assert max(hi, 1 - lo) <= cap
ends = a - knots[0][0] + knots[-1][0] - b
baseline = (b - a) * cap**2 + ends
show(b - a, cap, ends, baseline)
width = Q('0.955')
assert a <= y - width < y < y + width <= b
for endpoint, threshold in [(left, z), (right, -z)]:
    feedback = int(F(y) <= endpoint)
    target = int(y <= threshold)
    assert feedback != target
    show(endpoint, feedback, target)
    for q in grid:
        d = abs(feedback - q)
        assert (q - target)**2 == (1 - d)**2 >= 1 - 2 * d
    lower = width * (1 - 2 * tol) - baseline
    assert lower > eps
    show(width, 1 - 2 * tol, lower, lower - eps)
print('Appendix pages 13, 14; equations 13, 14')
print('OK')
