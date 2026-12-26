from itertools import product
import sympy as sp

m = n = 2
alpha = sp.Rational(7, 10)
x, u, v = sp.symbols('x U1 U2', real=True)
s = x
f = x
assert 0 < alpha < 1 and s.is_polynomial(x)
assert sp.limit(f, x, 0, dir='+') == 0 and sp.diff(f, x) >= 1
inverse, = sp.solve(f - alpha, x)
beta = sp.floor(inverse * (m + 1)) - 1
a = m - beta + 1
assert a > 0 and beta > 0
claimed = a / (a + beta)
print('Theorem 4.1 (p. 4): alpha', float(alpha), 'Be', (a, beta), 'mean', claimed)

# Ordered iid uniform calibration scores; conditional test masses are interval lengths.
def mean(expr):
    return sp.integrate(sp.factorial(m) * expr, (u, 0, v), (v, 0, 1))

mass = [u, v-u, 1-v]
assert mean(1) == 1 and sum(mass) == 1
p = [sp.Rational(k + 1, m + 1) for k in range(m + 1)]
for k, value in enumerate(p):
    assert mean(mass[k]) == sp.Rational(1, m + 1)
    assert mean(sum(mass[:k+1])) <= value
cut = [alpha * i / n for i in range(1, n + 1)]
assert not set(cut).intersection(p)
print('Definition 3.3 (p. 3):', p, list(map(float, cut)))

prob = [0] * (n + 1)
fixed = 0
for pair in product(range(m + 1), repeat=n):
    weight = sp.prod(mass[k] for k in pair)
    values = sorted(f.subs(x, p[k]) for k in pair)
    r = max((i for i, z in enumerate(values, 1) if z <= cut[i-1]), default=0)
    prob[r] += weight
    fixed += weight * sum(1 for z in values if z > alpha) / n

assert sp.expand(sum(prob)) == 1
assert sp.expand(prob[2] - v**2) == sp.expand(prob[1] - 2*u*(1-v)) == 0
q = sp.expand(sum(w*(n-r) for r, w in enumerate(prob)) / n)
assert sp.expand(q - (1-v**2-u*(1-v))) == 0
actual = mean(q)
assert actual == sp.Rational(5, 12) < claimed
print('P(2), P(1):', sp.factor(prob[2]), sp.factor(prob[1]))
print('moments:', mean(v**2), mean(u*(1-v)))
print('Q:', q, 'mean', actual, 'gap', claimed-actual)
fixed = sp.expand(fixed)
assert fixed == 1-v and mean(fixed) != actual
assert sp.expand(q-fixed-(v-u)*(1-v)) == 0
# CDF of the maximum of two independent uniform scores.
cdf = 1 - (1-x)**m
assert sp.diff(cdf, x) == 2*(1-x) and mean(fixed) == sp.integrate(x*cdf.diff(x), (x, 0, 1))
print('Appendix A.1 (p. 11):', fixed, 'Be(1, 2) mean', mean(fixed), 'difference', sp.factor(q-fixed))
print('OK')
