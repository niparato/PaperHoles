from fractions import Fraction as F
from math import log

m = 2
p = F(1, 4*m)
# The only state-action pair transitions to state 0 with these rewards.
kernel = {(0, 0): 1-p, (0, 1): p}
assert all(w > 0 for w in kernel.values())
assert sum(w for (s, r), w in kernel.items() if s == 0) == sum(kernel.values()) == 1
law = {r: w for (s, r), w in kernel.items()}
mean = sum(r*w for r, w in law.items())
assert mean == p
levels = [F(2*i-1, 2*m) for i in range(1, m+1)]
cdf = {x: sum(w for r, w in law.items() if r <= x) for x in law}
assert 0 < min(levels) <= max(levels) < cdf[0] < 1
print('Definition 3.1: levels', *levels, 'F(0)', cdf[0])
quantiles = []
margins = []
for tau in levels:
    assert tau not in cdf.values()
    q = min(x for x in law if cdf[x] > tau)
    assert q == 0
    quantiles.append(q)
    # Representatives of x <= 0, 0 < x <= 1, and x > 1.
    for x in (0, 1, 2):
        increments = {r: tau - int(r < x) for r in law}
        assert max(map(abs, increments.values())) <= 1
        drift = sum(law[r]*d for r, d in increments.items())
        assert drift == (tau if x == 0 else tau-cdf[0] if x == 1 else tau-1)
        margins.append(drift if x == 0 else -drift)
        assert sum(w*increments[r]**2 for r, w in law.items()) <= 1
        print('Eq. (17b): level', tau, 'x', x, 'drift', drift)

margin = min(margins)
assert margin == F(1, 8) > 0
print('Drift margin:', margin, 'second moment decrease coefficient:', 2*margin)

# Initial and next steps; the infinite series tests are analytic.
for t in (0, 1):
    a = F(1, t+2)
    b = a/log(t+2)
    assert 0 < a <= F(1, 2) and 0 < b <= 1/(2*log(2))
    print('t', t, 'a', a, 'b', b)

limit = sum(quantiles)/m
# Integrate the inverse CDF over its constant pieces.
left = integral = F(0)
for x in sorted(cdf):
    integral += x*(cdf[x]-left)
    left = cdf[x]
assert integral == mean
assert limit == 0 and mean-limit == F(1, 8) > 0
print('Eq. (12) midpoint mean / (17a) limit:', limit)
print('Lemma 4.2 integral:', integral, 'Theorem 4.3 shortfall:', mean-limit)
residual = sum(w*(r-limit) for r, w in law.items())
assert residual > 0 and sum(w*(r-mean) for r, w in law.items()) == 0
assert all(abs(r-mean) <= 1 for r in law)
print('Algorithm 1 limiting drift per unit step:', residual)
print('OK')
