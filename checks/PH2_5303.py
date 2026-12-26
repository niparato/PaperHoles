from fractions import Fraction as Q
from math import ceil, exp, log, sqrt

print('Theorem 3.1, Definition 2.4, Assumptions 2.1-2.3, Lemma A.3 p. 27')
print('Appendix A.2: (28), (32) p. 11, (35) p. 12, (42) p. 13, (61) p. 15')
phi = ((1, 0), (0, 1))
theta = (0, 1)
s, delta, b = Q(1, 1000), Q(1, 10), 1
beta = (b-s, 2)
variance = (1, 1)
assert 0 < delta < Q(1, 2)
assert phi[0][0]*phi[1][1] != phi[1][0]*phi[0][1]
assert all(v > 0 for v in variance)

def means(p):
    return tuple(sum(a*x for a, x in zip(p, row)) for row in phi)

f, g = means(theta), means(beta)
assert b not in g and [i for i in range(2) if g[i] <= b] == [0]
assert f[1] >= f[0] and g[1] > b  # D2
print('s, delta:', float(s), float(delta), 'means:', f, g)

# With basis features the two inverse squared norms are the diagonal
# entries of Lambda. The increasing and decreasing costs meet at w.
a, c = (Q((b-y)**2, v) for y, v in zip(g, variance))
w = c/(a+c)
assert 0 < w < 1 and w*a == (1-w)*c > 0
H = 2/(w*a)
assert H == 2/s**2 + 2
ratio = (1-delta)/delta
kl = delta*log(1/ratio) + (1-delta)*log(ratio)
lower = H*kl
print('H* =', H, 'kl =', float(1-2*delta), 'log', ratio, 'lower =', f'{lower:.2f}')

# Project onto the closed half-line for arm 1, with and without
# the necessary closed feasibility half-line for arm 2 (objectives fixed).
def cost(h):
    return sum(Q(weight, 2*v)*(x-y)**2 for weight, v, x, y in zip((w, 1-w), variance, g, h))

relaxed = (max(g[0], b), g[1])
valid_limit = (relaxed[0], min(g[1], b))
assert relaxed[1] > b and valid_limit == (b,b)
assert cost(relaxed) == w*s**2/2 < cost(valid_limit) == (w*s**2+1-w)/2
print('at w =', w, 'relaxed and valid costs:', cost(relaxed), cost(valid_limit))

# Repair: with the extra condition of Definition 2.4, instances without a
# feasible arm are alternatives too. Moving only arm 1 across b then costs
# w*s^2/2 in the limit, and the two terms of (6) are exact.
eps = Q(1, 10**9)
only_first, only_second = (b+eps, g[1]), (g[0], b-eps)
assert min(only_first) > b > max(only_second)  # no feasible arm; arm 2 wins
for moved in (only_first, only_second):
    assert 0 < cost(moved)-1/H < eps
print('with instances without a feasible arm, both terms of (6) tend to 1/H*')

# Two Gaussian tails per mean; sum n^-2 < 1 + integral_1^infty x^-2 dx.
count = len(f)+len(g)
scale = 4*count
assert 2*count*delta/scale == delta/2
N = ceil(256*log(1/delta))
L = log(scale*N**2/delta)
r = sqrt(2*L/N)
assert L > 2 and r <= 0.5  # derivative of r_n^2 has sign 2-log(...)
rate = (g[1]-b-Q(1, 2))**2/(2*variance[1])
assert rate == Q(1, 8)
tail = exp(-N*rate)/(1-exp(-rate))
assert tail < 1/rate
upper = 2*(N+1/rate)
print('scale, cutoff multiplier, N, radius, rate:', scale, 256, N, r, rate)
print('pull bound', upper, 'gap exceeds', int(lower-upper))
assert upper < lower and int(lower-upper) < lower-upper
print('OK')
