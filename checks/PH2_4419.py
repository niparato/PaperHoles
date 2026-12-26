from fractions import Fraction as F
from itertools import combinations, product
from math import comb, log, perm

print('Theorem 3.3, Eqs. (2.1), (3.2), (3.3); pp. 3, 5, 6, 17, 21, 22')
vertices = range(4)
edges = list(combinations(vertices, 2))
law = {F(1): F(1, 2), F(5, 4): F(1, 2)}
assert min(law) > 0 and max(law) < 2 * min(law)
assert sum(law.values()) == 1 and min(law.values()) > 0
print('edge law:', [(str(x), str(p)) for x, p in law.items()])
# n = 256 makes exp(lambda/8) integral for every product below.
m, K, eps = 16, 2, 1
n = m**2
assert 4 <= m <= n and m**K == n and eps > 0
assert 2**8 == n


def exponential(t):
    power = 8 * t / eps
    assert power.denominator == 1
    return F(2)**int(power)


distinct, repeated, sums = set(), set(), set()
mass = F(0)
for values in product(law, repeat=len(edges)):
    d = {(i, i): F(0) for i in vertices}
    prob = F(1)
    for (i, j), v in zip(edges, values):
        d[i, j] = d[j, i] = v
        prob *= law[v]
    mass += prob
    for i, j, k in product(vertices, repeat=3):
        assert d[i, j] == d[j, i] and (d[i, j] == 0) == (i == j)
        assert d[i, j] <= d[i, k] + d[k, j]
    for x, y, z, w in product(vertices, repeat=4):
        def g(i, j):
            return (d[i, w] + d[j, w] - d[i, j]) / 2

        a, b, c = g(x, y), g(y, z), g(x, z)
        h = min(a, b) - c
        s = d[x, z] + d[y, w]
        t = d[x, y] + d[z, w]
        u = d[x, w] + d[y, z]
        assert 2*h == s - max(t, u)
        if len({x, y, z, w}) == 4:
            sums.update((s, t, u))
            distinct.add(h)
        else:
            repeated.add(h)
        f = exponential(-c) / (exponential(-a) + exponential(-b))
        assert exponential(h)/2 <= f <= exponential(h)
assert mass == 1 and max(repeated) == 0
lo, hi = min(distinct), max(distinct)
assert hi == -lo == (max(sums) - min(sums))/2 == F(1, 4)
print('pair sums:', min(sums), max(sums), 'h:', lo, hi, 'repeat maximum:', max(repeated))
# Compare exponentials of the bounds, without rounding logarithms.
def lower(size):
    return perm(size, 4) * exponential(lo) / 2


upper_batch = m**4 * exponential(hi)
assert K * lower(m) > exponential(hi + eps)
assert lower(n) > upper_batch * exponential(F(eps))
print('m, n, K, epsilon:', m, n, K, eps)
print('batched lower vs true upper times exp(lambda*epsilon):', K*lower(m), exponential(hi+eps))
print('full lower vs batch upper times exp(lambda*epsilon):', lower(n), upper_batch*exponential(F(eps)))
# log((s)_4) ~ 4 log s, log m / log n = 1/K.
batch_limit = F(4, K)*eps + lo
error_limit = batch_limit - hi
proof_limit = 4*eps + lo - (F(4, K)*eps + hi)
assert error_limit > eps and proof_limit > eps
print('lower bound limits:', batch_limit, error_limit, proof_limit)
print('success probability:', int(error_limit <= eps), 'claimed lower bound limit:', 1 - F(0, eps**(2*K)))
# The common log(mu) cancels from the two centers on p. 21.
center_gap = (4 - F(4, K))*eps
printed_term = (1 - F(1, K))*eps
assert center_gap > printed_term and 2*eps + printed_term <= 3*eps
assert 3*eps > eps
print('center gap vs term used:', center_gap, printed_term, 'final bound:', 3*eps)
assert hi - max(repeated) < eps

# Fixed width: check a four-point witness and the all-short batch.
m, K = 6, 16
n = m**K
p = F(1, 256)
short, long = 2, 4
assert 0 < p < 1 and 0 < short < long <= 2*short
assert 4 <= m <= n and n == 6**K and eps == 1
x, y, z, w = vertices
diagonals = {(x, z), (y, w)}
witness = F(1)
for edge in edges:
    witness *= p if edge in diagonals else 1-p
assert witness == p**2 * (1-p)**4 > 0
for pattern in (set(), diagonals):
    def dist(i, j):
        if i == j:
            return 0
        return long if tuple(sorted((i, j))) in pattern else short

    def contribution(i, j, k, l):
        def g(u, v):
            return F(dist(u, l) + dist(v, l) - dist(u, v), 2)
        return min(g(i, j), g(j, k)) - g(i, k)

    maximum = max(contribution(*q) for q in product(range(m), repeat=4))
    if not pattern:
        assert maximum == 0
    else:
        assert maximum == contribution(x, y, z, w) == long-short == 2

count = comb(m, 2)
alpha = -count * log(1-p) / log(m)
assert (1-p)**count > F(1, m) and 0 < alpha < 1
print('m, K, n:', m, K, n, 'long, short probabilities:', p, 1-p)
print('edges per batch:', count, 'alpha:', alpha, 'witness probability:', witness)
# exp(lambda) = n. Bound the conditional miss probability by
# (1-witness)^groups <= 1/(1 + groups*witness) by Bernoulli.
assert K*m**4 < n**(maximum-eps)
groups = (n-m*K)//4
hit_lower = 1 - 1/(1 + groups*witness)
failure_lower = (1-p)**(count*K) * hit_lower
assert groups > 0 and failure_lower > F(1, n)
print('smoothed upper:', log(K*m**4)/log(n), 'failure lower:', float(failure_lower))
# With lambda = kappa*log(n) the smoothed upper bound log(K*m^4)/lambda is below 1 once K is large.
for kappa, large in ((F(1, 10), 64), (F(1), 5), (F(5), 1)):
    assert (large*m**4)**kappa.denominator < m**(large*kappa.numerator)
print('kappa and a sufficient K:', [('1/10', 64), ('1', 5), ('5', 1)])

# Repair. The bounds on f give Delta - log(2)/lambda <= estimate <= Delta + log(K*m^4)/lambda.
# Divided by epsilon, the last term tends to 4/K for lambda ~ log(n)/epsilon and n = m^K,
# and to 4/(5K) for lambda = 5*log(n)/epsilon.
smoothing = max([F(4, k) for k in range(5, 1000)] + [F(4, 5*k) for k in range(1, 5)])
assert smoothing == F(4, 5) and smoothing + F(1, 9) < 1
# Four distinct points reach the largest h with a fixed probability, here for the first law.
theta = F(0)
for values in product(law, repeat=len(edges)):
    xy, xz, xw, yz, yw, zw = values
    if (xz + yw - max(xy + zw, xw + yz))/2 == max(law) - min(law):
        theta += F(1, 2)**len(edges)
assert theta > 0
print('repair: smoothing term over epsilon at most', smoothing, 'theta for the first law:', theta)
print('OK')
