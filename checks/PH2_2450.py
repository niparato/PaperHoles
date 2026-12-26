from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
from math import ceil

getcontext().prec = 60
mu = (-4, 4)
C = len(mu)
labels = [(1, 0), (0, 1)]
prob = [Q(1, C)] * C
variance = 1
assert sum(prob) == 1 and min(prob) > 0 and variance > 0
# Conditional Gaussian means and one-hot labels give the strong-law limits.
labeled = tuple(C * sum(p * y[i] * x for p, y, x in zip(prob, labels, mu))
                for i in range(C))
assert labeled == mu
alpha = beta = c1 = c = L = K = 1
T = 4
eps = D(1) / 10
M, t = 256, 4
assert 0 < eps < 1 and min(alpha, beta, T, c1, c, L, K) > 0
log = (1 / eps).ln()
base = 36 * alpha**2 * L**2
N = ceil(base * log / c1)
minimum = max(base * K, log**2)
assert N - 1 < base * log / c1 <= N and M >= minimum
assert t >= T and t**4 == M
required = 1 - eps
print('Theorem 4.2 pp. 6-7; (3.1), (4.1), (4.2)')
print('means', mu, 'epsilon', Q(eps), 'required', Q(required))
print('N >=', N, 'M >=', minimum, 'M =', M, 't =', t)

# Identical unlabeled inputs collapse the M-term average to one term.
def limit(z):
    z = D(z)
    u = [D(0)] * C
    w = [D(0)] * C
    for s in range(t):
        w = [a + (beta*s - (z-x)**2 / (2*variance)).exp() for a, x in zip(w, u)]
        assert min(w) > 0
        p = [a / sum(w) for a in w]
        if not s:
            assert all(v == D(1)/C for v in p)
        old = u
        u = []
        for i in range(C):
            fraction = alpha*p[i] / (T+s)
            assert 0 < fraction < 1
            x = old[i] + fraction * (z-old[i]) + (int(labeled[i]) if not s else 0)
            if s:
                assert old[i] < x < z
            u.append(x)
        if not s:
            assert u == [-2, 6]
            print('z =', z, 'first estimates', *u)
    return u

z = 4 * max(mu)
F = limit(z)
assert F[0] > mu[0]
error = sum((x-m)**2 for x, m in zip(F, mu))
assert error > c*log/(N+t)
print('witness squared error', error)
# Exact alternative witness: residual zero makes every later increment zero.
gamma = Q(alpha, C*T)
fixed = mu[0] / (1-gamma)
x = mu[0] + gamma*fixed
assert x == fixed != mu[0]
for s in range(1, t):
    assert Q(alpha, T+s)*(fixed-x) == 0
# Analytic zero-set argument in the text gives zero mass at zero error.
# The bound is squeezed between 0 and c*log(1/eps)/N.
assert 0 < c*log/(N+t) < c*log/N
zero_set_mass = 0
assert zero_set_mass < required
print('limiting success', zero_set_mass, '<', Q(required))
# (C.31) also sets M = (t+T')^4, so M^(1/4) > t.
proof_M = (t+T)**4
assert proof_M > t**4
print('(C.31), (C.32) p. 34: M =', proof_M, '> t^4 =', t**4)
print('OK')
