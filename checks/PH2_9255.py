from sympy import Rational, diff, exp, integrate, limit, log, oo, simplify, symbols

half = Rational(1, 2)
x = (half**2, half**2)
a, b, s, w, m = symbols('a b s w m', positive=True)
g = 1 + half*(2*a-1)*(2*b-1)
# A bilinear polynomial attains its extrema at corners.
lo = min(g.subs({a: i, b: j}) for i in (0, 1) for j in (0, 1))
assert lo == half
ma = integrate(g, (b, 0, 1))
mb = integrate(g, (a, 0, 1))
assert ma == mb == 1 and g != ma*mb
for z in (a, b):
    response = log(z/(1-z))
    assert simplify(1/(1+exp(-response))-z) == 0
# Independent test draw from the equal mixture, conditional on any inputs.
F = integrate((ma+mb)/2, (w, 0, s))
assert F.is_polynomial(s) and diff(F, s) > 0
assert diff(F, a) == diff(F, b) == 0
truth = F.subs(s, half)
median = half/diff(F, s)
assert F.subs(s, median) == half and truth == half
U = F.subs(s, a)
assert U == a
marginal = integrate(ma, (a, 0, truth))
assert marginal == half

# At this input every coordinate choice gives the same unit CDF jump.
jump_at = Rational(1, 4)
assert all(y <= jump_at for y in x) and not any(y < jump_at for y in x)

# For m=floor(n**(1/4)), n >= m**4. Use this worst case.
mean_min = lo*m**4/m**2
cutoff = m**4/(4*m**2)
assert simplify(cutoff/mean_min) == half
weight_max = 1/cutoff
assert limit(weight_max, m, oo) == limit(1/m, m, oo) == 0
fallback = m**2*exp(-mean_min*(1-half)**2/2)
assert simplify(fallback - m**2*exp(-m**2/16)) == 0
assert limit(fallback, m, oo) == 0
# Independent replacement labels: sum p_i^2 <= max p_i * sum p_i.
assert simplify(half**2-s*(1-s)-(s-half)**2) == 0
assert limit(weight_max*half**2, m, oo) == 0

# On the grid event the indicator is constant throughout the query cell.
# Check both endpoints and every possible label between them by monotonicity.
for k in (5, 8, 32):
    left = Rational(int(k*x[0]), k)
    right = left + Rational(1, k)
    assert left <= x[0] < right < half
    assert integrate(g, (a, left, right), (b, left, right)) >= lo/k**2
    count = int(cutoff.subs(m, k)) + 1
    weights = [Rational(1, count)]*count
    assert sum(weights) == 1 and max(weights) <= weight_max.subs(m, k)
    labels = [left + (right-left)*i/count for i in range(count)]
    cdf = sum(p for p, y in zip(weights, labels) if y <= half)
    d7 = sum(p for p, y in zip(weights, labels) if U.subs(a, y) <= truth)
    q = next(y for i, y in enumerate(labels, 1) if i*weights[0] >= half)
    assert cdf == d7 == 1 and left <= q < right

# For every m>4, x[0]+1/m < half. Squeeze the median and D.7.
assert 1/(half-x[0]) == 4
q_limit = limit(x[0]-1/m, m, oo)
assert q_limit == limit(x[0]+1/m, m, oo)
d7_lower = d7*(1-fallback)
assert limit(d7_lower, m, oo) == cdf == 1
assert d7_lower.subs(m, 32) > marginal
assert cdf-truth == half and median-q_limit == half**2
print('Equations (10), (15), (16), (24), (25); Appendix D p. 14, E p. 17')
print('density minimum', lo, 'fallback bound', fallback)
print('CDF and D.7 limit, target, gap:', cdf, truth, cdf-truth)
print('median limit, target, gap:', q_limit, median, median-q_limit)
print('OK')
