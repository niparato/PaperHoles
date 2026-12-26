from fractions import Fraction as Q

n, T, R = 26, 10**6, 10**20
eta = Q(1, 100)
m = tau = delta = 1
sigma = Q(1, 10**8)
q = [1] * n
r = [R] + [1] * (n - 1)
g0 = Q(sum(q), n)
F0 = Q(sum(q)**2, 2*n)
# Hessian on q: all entries 1/n, rank one, eigenvalue n/n.
L = n * Q(1, n)
grad = [(g0, 0)] * n
sample = client = grad  # singleton distribution and client population
assert sample == client == grad and 0 < sigma and L > 0
energies = [u*u + v*v for u, v in grad]
k = max(energies) / sum(energies)
d = 1 - 16*k
assert all(e == k*sum(energies) for e in energies) and d > 0
limit = d / (6*L*tau)
assert 0 < eta and 30*eta**2 < limit**2
print('layers, loss denominator, T, R:', n, 2*n, T, R, 'base 10, exponent 20')
print('eta, kappa, cap:', eta, k, '1/16; step limit', limit, '/sqrt(30)')

# g is the mean of q. One stale component comes from round s < t.
g1 = (1-eta)*g0
h = eta/n
a = 1 - (n-delta)*h
assert 0 < a < 1 and a*g1+h*g0 <= g1 < g0
# Reduced denominators: multiplying by a or h adds the same
# positive number of factors of two, so the newer term dominates.
def twos(x):
    return (x & -x).bit_length()-1

assert twos(g1.denominator) > twos(g0.denominator)
assert twos(a.denominator) == twos(h.denominator) == 3
c = -h*g0/(1-a)
b = g1-c
assert b > 0 and a*c-h*g0 == c and c+b == g1
print('g0, g1, a, h, c, b:', g0, g1, a, h, c, b)

# Until the first miss, q_0 = 1-t*eta and all other q's coincide.
lo = Q(1, 13000)
assert c+b*a**336 > lo and c+b*a**337 < -lo
q_bound = (n*g0+1+T*eta)/(n-1)
assert q_bound**2 + max(r[1:])**2 < 403**2
# Inverse scores, cancelling 1/eta. Allow a cached score on layer 0.
miss = (T-1)*(n-1)*403/lo/(r[0]/g0)
eps = Q('1.4e-6')
assert miss < eps < 1
print('rounds 337, 338; |g| >', lo, 'norm < 403; miss < 1.4 x 10^-6')

N = T-1
# Enclose a**N without constructing million-digit integers.
assert N >= 2000 and a**2000 < Q(1, 10**8)
# Negative cross term: replace its geometric sum by the infinite sum.
S = n*(g0**2 + N*c*c + 2*c*b/(1-a) + b*b*(1-Q(1, 10**16))/(1-a*a))
lhs = (1-eps)*S
rhs = 4*F0/(d*eta*tau) + 4*T/d*(L*eta/m+4+9*L**2)*sigma**2 + 1080*T*L**2*eta**2*tau**2/d*sigma**2
assert lhs > Q('42844.35') and rhs < Q('13520.000000014')
assert lhs-rhs > 29324 and lhs > rhs
print('F0:', F0, 'coefficient 1080; geometric cutoff 2000; tail < 10^-8')
print('LHS > 42844.35; RHS < 13520.000000014; gap > 29324')
old = (1-eps)*N*g0**2
current = N*g1**2
assert old > current and (1-eps)*g0**2 > g1**2
print('p. 25 stale >=', old, 'current <=', current)
print('OK')
