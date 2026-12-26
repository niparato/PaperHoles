from math import comb
from sympy import Rational as R, symbols, diff, expand, solve, ceiling

n = 10000
w, gamma, nmin = 1, R(1, 10), n
T = n + w
alpha, xi = R(1, 5), R(1, 2)
s = 1 - alpha
assert 0 < gamma <= R(1, 10) and 0 < xi < 1 and 0 < alpha < 1
# Algorithm 1: every anchor matches itself, irrespective of ties.
size = len(range(w, T))
assert all(size - matches < nmin for matches in range(1, size + 1))
assert size >= nmin
# For iid inputs, disjoint patch index sets are independent at all positive lags.
assert w > 0 and set(range(w)).isdisjoint(range(1, w + 1))
beta_sum = sum(1 for lag in range(1, w))  # upper bound on sum of square roots
assert beta_sum == 0
sigma = beta_sum
rho = 0 if sigma == 0 else None
# Every conditional target law has the same uniform support and density.
laws = [(0, 1) for t in range(w, T + 1)]

def cdf(x, law):
    a, b = law
    return min(1, max(0, (x - a) * R(1, b - a)))

# Piecewise linear CDFs: check the knots.
m = max(abs(cdf(x, law) - cdf(x, laws[-1]))
        for law in laws[:-1] for x in law + laws[-1])
C = 1
assert m == 0 and m <= 2*C*gamma
print('Theorem 5.6, Assumption 5.2, Eqs. (10), (16), (49) p. 17')
print('n =', n, 'gamma =', gamma, 'm =', m, 'rho =', rho)

h, b, tau, delta = symbols('h b tau delta', real=True)
d = h/4
c = s/2 + d
q = b - 1 + tau - h + h*(tau-c)**3
assert expand(diff(q, tau) - 1 - 3*h*(tau-c)**2) == 0
assert 0 < c.subs(h, 0) < c.subs(h, 1) < 1
width = expand(q.subs(tau, s+delta) - q.subs(tau, delta))
assert expand(width - s - h*(3*s*(delta-d)**2 + s**3/4)) == 0
opt, = solve(diff(width, delta), delta)
assert opt == d and diff(width, delta, 2) == 6*s*h
assert 0 < opt.subs(h, 1) and (4*alpha)**4 > R(1, 3)
upper = expand(q.subs(tau, s+opt))
loss = expand(s - upper.subs(b, 1))
assert 0 < loss.subs(h, 1) < s and diff(upper, b) == 1
assert loss == R(343, 500)*h and loss-opt == R(109, 250)*h
print('width =', width, 'upper =', upper, 'loss minus adjustment =', loss-opt)

hn = R(1, n)**R(1, 4)
adjustment = opt.subs(h, hn)
assert 0 < adjustment < alpha and 0 < hn <= 1
cap = upper.subs({h: hn, b: 1})
lhs_min = s - cdf(cap, laws[-1])
rhs = m + rho + adjustment + R(1, size)
assert lhs_min > rhs and 0 < 1-xi
assert lhs_min-rhs == (loss-opt).subs(h, hn) - R(1, size)
print('h =', hn, 'delta =', adjustment, 'success = 0, required =', 1-xi)
print(f'error >= {float(lhs_min):.4f}, bound = {float(rhs):.4f}, gap >= {float(lhs_min-rhs):.4f}')

# Equation (49) on sorted leaf targets i/n.
targets = [R(i, n) for i in range(1, n+1)]
level = s + adjustment
rank = ceiling(size*level)
empirical = targets[rank-1]
estimate = q.subs({b: max(targets), h: hn, tau: level})
assert R(rank-1, size) < level <= R(rank, size)
assert estimate == cap < empirical
print(f'rank = {rank}, empirical = {float(empirical):.3f}, estimate = {float(estimate):.4f}')

# Empirical quantile of Eq. (49) for independent residuals max(0, 2U - 1):
# 0 with probability 1/2, uniform on [0, 1] otherwise, CDF (1 + x)/2.
def order_cdf(N, k, x):
    """P(k-th smallest of N uniforms <= x) = P(Bin(N, x) >= k)."""
    a, c = int(x.p), int(x.q)
    total = sum(comb(N, i) * a**i * (c-a)**(N-i) for i in range(k, N+1))
    return R(total, c**N)

N = 1000
k = int(s*N) + 1
# With at least alpha*N zeros the lower quantile is 0 for 0 < delta <= alpha,
# so Eq. (10) takes the smallest upper rank k and delta <= 1/N.
few_zeros = 1 - order_cdf(N, int(alpha*N), R(1, 2))
near = order_cdf(N, k, s + R(2, N)) - order_cdf(N, k, s - R(2, N))
fail = 1 - near - few_zeros
assert fail >= R(87, 100) > xi
print(f'empirical quantile, n = {N}: error > 2/n with probability >= {float(fail):.4f}')
print('OK')
