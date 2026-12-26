from fractions import Fraction as Q
from math import isqrt


def root(q):
    r = Q(isqrt(q.numerator), isqrt(q.denominator))
    assert r * r == q
    return r


# Each singleton distribution contains (constant, coefficient of sin x).
clients = [[(Q(15, 16), Q(15, 16))]] * 200 + [[(Q(1, 16), -Q(1, 16))]] * 200
m = len(clients)
T = 10000
d = K = L = G = 1
eta, gamma1, gamma2 = Q(1, 4), Q(1, 100), Q(1, 10)
beta1 = beta2 = Q(99, 100)
sigma2 = 0
assert 0 < eta <= Q(1, 4*L*K)
assert gamma1 == 1/(L*root(T)) and 1-beta1 == 1/root(T)
assert 0 < beta1 == beta2 < 1 and gamma2 > 0
x = 0
# All clients have the same participation schedule.
participants = range(m)
n = len(participants)
rounds = range(T+1)  # including initialization
tau = max(b-a for a, b in zip(rounds, rounds[1:]))
assert n == m and tau == 1
print('Theorem 4.4, Assumptions 4.1, 4.2, 4.3; Appendix B pp. 14, 17')
print(m, n, tau, T, eta, gamma1, gamma2, beta1, beta2)
coeff = []
for samples in clients:
    b = sum(s for _, s in samples)/len(samples)
    # |cos x|, |sin x| <= 1; variance is bounded by coefficient variance.
    assert abs(b) <= L and all(abs(s) <= G for _, s in samples)
    assert sum((s-b)**2 for _, s in samples)/len(samples) <= sigma2
    coeff.append(b)
f0 = sum(c for [(c, s)] in clients)/m
p = sum(coeff)/m
minimum = f0-abs(p)
phi = sum(abs(b)/G for b in coeff)
g = [-eta*b for b in coeff]
print(*clients[0][0], *clients[-1][0], f0, p, minimum, f0-minimum, phi)
for z in sorted(set(g)):
    print('displacement', z, 'count', g.count(z))
# Write each momentum as a common scalar times its displacement.
# The affine recurrence maps [0,1] into (0,1], so signs never change.
for a in (0, 1):
    assert 0 < beta1*a + (1-beta1) <= 1
    assert 0 < beta2*a + (1-beta2) <= 1
v = [beta1*0 + (1-beta1)*z for z in g]
assert all(w*z > 0 for w, z in zip(v, g))
delta = Q(sum(1 if w > 0 else -1 for w in v), n)
assert delta == 0 and abs(gamma2*x) < 1
assert x + gamma1*(delta-gamma2*x) == x
assert sum(g)/n != 0
psi = sum(abs(p) for _ in range(T))/T
terms = [L*(f0-minimum)/root(T), 3*G*root(d)*phi/(n*T*(1-beta2)),
         6*eta*d*tau/(L*T*(1-beta2)),
         12*eta/T*root(d*(2*K*sigma2+4*K**2*sigma2+4*K**2*G**2)/(1-beta2)),
         6*G*d/root(n), 2*d/root(T)]
rhs = sum(terms)
print('Eq. (3), coefficient 12:', *terms, 'sum', rhs, 'Psi', psi, 'gap', psi-rhs)
assert psi > rhs
s = (p > 0)-(p < 0)
B = abs(gamma1*eta*p/G+s)
eps = gamma1*eta*p/G + gamma1*sum(v)/(n*K*G)
bound = abs(eps)+2*root(Q(d,n))
r = [s-gamma1*w/(K*G) for w in v]
assert min(r) > 0 and sum(r)**2 > sum(z*z for z in r)
print('Eq. (8):', B, eps, bound)
assert B > bound
print('OK')
