from fractions import Fraction as F
from math import comb

T, w = 128, 1
gamma, delta = F(1023, 1024), F(1, 2048)
assert 0 < gamma < 1 and delta > 0 and T % w == 0
# Integrate the piecewise constant densities on the two state intervals.
intervals = [(-2, -1), (1, 2)]
a, b = 0, 1
pi = beta = F(1, b - a)
kappa = pi / beta
assert pi * (b - a) == beta * (b - a) == kappa == 1
r = [-1, 1]
for (lo, hi), sign in zip(intervals, r):
    assert hi - lo == 1 and min(lo * sign, hi * sign) > 0
B = max(map(abs, r)) * sum(gamma**j for j in range(w))
assert B == 1
mu = [F(1, 2)] * 2
assert sum(mu) == 1 and min(mu) > 0


def kernel(p):
    assert 0 < p < 1
    K = [[1-p, p], [p, 1-p]]
    for i, row in enumerate(K):
        assert sum(row) == 1
        assert sum(m * z for m, z in zip(mu, row)) == mu[i]  # symmetric K
        assert sum(q * y for q, y in zip(row, r)) == (1-2*p)*r[i]
        # The reward uses the starting sign, regardless of the endpoint.
        outcomes = [(q, r[i]) for q in row]
        assert sum(q*y*y for q, y in outcomes) == sum(q*y for q, y in outcomes)**2
    return K


P, Q = kernel(2*delta), kernel(delta)
errors = [sum(abs(x-y) for x, y in zip(u, v))/2 for u, v in zip(P, Q)]
assert min(errors) == max(errors) == delta
assert sum(m*e for m, e in zip(mu, errors)) == delta
assert sum(m*y for m, y in zip(mu, r)) == 0


def second(K, discount):
    # Conditional first and second moments, adding one reward at the front.
    mean = square = [F(0)] * 2
    for _ in range(T):
        u = [sum(q*x for q, x in zip(row, mean)) for row in K]
        v = [sum(q*x for q, x in zip(row, square)) for row in K]
        mean = [y + discount*x for y, x in zip(r, u)]
        square = [y*y + 2*discount*y*x + discount**2*z for y, x, z in zip(r, u, v)]
    assert sum(m*x for m, x in zip(mu, mean)) == 0
    return sum(m*x for m, x in zip(mu, square))


def increase(d):
    diff = second(Q, d) - second(P, d)
    weights = [F(0)]
    for i in range(T):
        weights.append(weights[-1] + d**(2*i))
    assert diff == 2*sum(d**k * weights[T-k] * ((1-2*delta)**k - (1-4*delta)**k)
                         for k in range(1, T))
    return diff


D = increase(gamma)
N = T // w
tv = kappa**w * delta
allowance = (2*B*tv/(1-gamma**w))**2 + 10*N**2*B**2*tv + 8*B**2*tv/(1-gamma**(2*w))
assert D > allowance
proof_diff = increase(F(1))
proof_bound = 2*N**2*tv*B**2
assert proof_diff > proof_bound
pair_tv = sum(mu[i]*abs(sum(Q[i][j]*Q[j][k]-P[i][j]*P[j][k] for j in range(2)))
              for i in range(2) for k in range(2))/2
assert pair_tv == ((1-2*delta)**2-(1-4*delta)**2)/2 > tv
# Repair: TV of the whole paths, from C(T, k) sign patterns with k changes.
path_tv = sum(comb(T, k) * abs((2*delta)**k*(1-2*delta)**(T-k) - delta**k*(1-delta)**(T-k))
              for k in range(T+1)) / 2
assert path_tv <= N*tv
repaired = 4*N**3*B**2*tv
assert D <= 4*N**2*B**2*path_tv <= repaired <= 10*N**3*B**2*tv
print('Theorem 3.3, Assumptions 3.1 and 3.2, Appendix D.1 p. 24, Lemma D.5, D.11 p. 30')
print('T, gamma, delta:', T, gamma, delta)
print('10 N^2 term:', 10*N**2*B**2*tv)
print(f'increase {float(D):.3f}, allowance {allowance} = {float(allowance):.3f}, excess {float(D-allowance):.3f}')
print(f'pair TV {pair_tv}, second moment difference {float(proof_diff):.3f} > {proof_bound}')
print(f'repair: path TV {float(path_tv):.3f} <= N tv = {N*tv}, '
      f'4 N^3 term {repaired} <= 10 N^3 term {10*N**3*B**2*tv}')
print('OK')
