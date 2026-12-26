from fractions import Fraction as F
from itertools import product
from math import ceil, prod

print('Proposition 4.6; (5), (12), (15), (16), (17); proof p. 13')
n, alpha, beta = 1, F(1, 50), F(1, 2)
tau = 1 - alpha
required = ceil((1 - beta) * (n + 1))
assert 0 < alpha < 1 and 0 < beta < 1 and required == n == 1
print('alpha, beta, target, required:', alpha, beta, tau, required)


def row(*percent):
    r = tuple(F(x, 100) for x in percent)
    assert len(r) == 4 and min(r) >= 0 and sum(r) == 1
    print('row:', ', '.join(f'0.{x:02d}' if x else '0' for x in percent))
    return r


P, Q = row(55, 20, 10, 15), row(12, 32, 46, 10)
R, S = row(82, 18, 0, 0), row(86, 14, 0, 0)
p = {'A': (0, 0, 1, 0), 'B': (1, 0, 0, 0)}
law = {('A', 'B'): F(1, 2), ('B', 'A'): F(1, 2)}
assert sum(law.values()) == 1
for order, mass in law.items():
    assert len(order) == n + 1 and law[order[::-1]] == mass > 0
for x, rows in [('A', (P, Q)), ('B', (R, S))]:
    assert sum(p[x]) == 1 and min(p[x]) >= 0
    assert max(r[p[x].index(1)] for r in rows) < 1


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def certify_A(i, j, fixed, level):
    # Equalize the weighted coefficients of the two free columns.
    a, b = Q[j] - Q[i], P[i] - P[j]
    weights = (int(100*a), int(100*b))
    assert min(weights) > 0
    w = tuple(dot(weights, col) for col in zip(P, Q))
    c = w[i]
    assert c == w[j] > 0
    for k in range(4):
        if k not in (i, j):
            assert w[k] != c and fixed[k] == int(w[k] > c)
    # Solve the two tight rows; nonzero determinant gives uniqueness.
    d = P[i]*Q[j] - P[j]*Q[i]
    assert d != 0
    u, v = level - dot(P, fixed), level - dot(Q, fixed)
    z = list(fixed)
    z[i], z[j] = (u*Q[j] - v*P[j])/d, (v*P[i] - u*Q[i])/d
    assert 0 <= min(z) <= max(z) <= 1
    assert dot(P, z) == dot(Q, z) == level
    assert c*sum(z) == sum(weights)*level - sum(max(t-c, 0) for t in w)
    print('weights', *weights, 'coefficients', *w, 'optimizer', *z)
    return z


ratio = (Q[2] - P[2]) / (P[0] - Q[0])
L = P[0]*ratio + P[2]
end = certify_A(0, 2, (0, 0, 0, 0), L)
assert end == [ratio, 0, 1, 0]
# Scaling preserves the tight rows, zero columns and cost bound down to zero.
assert R[0] > max(R[1:]) and S[0] > R[0]
la, lb = tau*L, tau*R[0]
assert 0 < la < L < lb < R[0] < 1
print('ratio, L, lambda_A, lambda_B:', ratio, L, la, lb)
A = {la: [t*la/L for t in end], lb: certify_A(1, 2, (1, 0, 0, 0), lb)}
B = {t: [t/R[0], 0, 0, 0] for t in (la, lb)}
for t, z in B.items():
    assert 0 <= min(z) <= max(z) <= 1
    assert dot(S, z) >= dot(R, z) == t == R[0]*sum(z)


def coverage(z, truth):
    # Sum over independent Bernoulli inclusions in (5).
    total = 0
    for bits in product((0, 1), repeat=4):
        total += dot(bits, truth)*prod(q if bit else 1-q for bit, q in zip(bits, z))
    assert total == dot(z, truth)
    return total


threshold = {'A': la, 'B': lb}
opt = {'A': A, 'B': B}
success = 0
for (cal, test), mass in law.items():
    t = threshold[cal]
    assert coverage(opt[cal][t], p[cal]) == tau
    value = coverage(opt[test][t], p[test])
    print(cal, 'calibration, test coverage', value)
    assert value < tau
    success += mass*(value >= tau)
loss = [int(coverage(A[t], p['A']) < tau) for t in (la, lb)]
assert loss == [0, 1] and sum(A[la]) < sum(A[lb])
assert A[lb][2] < A[la][2]
print('A losses', *loss, 'success', success, 'bound', 1-beta)
assert success < 1-beta and 1-success > beta

# Independent uniform inputs from A, A', B. A' has the credal set of A and its own true law.
truth = row(0, 0, 99, 1)
# On [0, L] entry 4 of the optimizer is zero and entry 3 is t/L, so coverage at A' is 0.99*t/L.
lc = tau/truth[2]*L
assert la < lc < L
print("A' first success / L, threshold:", lc/L, lc)
p["A'"], threshold["A'"] = truth, lc
A[lc], B[lc] = [t*lc/L for t in end], [lc/R[0], 0, 0, 0]
opt["A'"] = A
assert coverage(A[lc], truth) == tau
wins = [(cal, test) for cal, test in product(threshold, repeat=2)
        if coverage(opt[test][threshold[cal]], p[test]) >= tau]
assert sorted(wins) == [('A', 'A'), ("A'", 'A'), ("A'", "A'"), ('B', 'B')]
independent = F(len(wins), len(threshold)**2)
print('independent inputs: successful pairs', *wins, 'success', independent, 'bound', 1-beta)
assert independent < 1-beta
print('OK')
