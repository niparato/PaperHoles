from fractions import Fraction as Q
from math import log, isclose

p, m, K, delta = Q(3, 2), 2, 1, Q(1, 4)
H, z = 30, 11
L0 = L1 = 1
sigma_p = 2
assert 1 < p <= 2 and 0 < delta < 1 and m > 0 and K == 1
# Hessian entries are 1 and cos(y), whose absolute maximum is 1.
assert max(1, 1) <= L0 and L1 >= 0
q = -p*z
mu = q + z
d = 3*p-2
batch = H*(2*p-2)/(3*d)
clip = H/(3*d)
server = -H*p/d
local = -H*5*p/(4*d)
rate = H*(2-2*p)/d
log_rate = (p-1)/p
assert batch == clip == 4 and server == -18 and local == Q(-45, 2)
assert log_rate == 1/(2*p) == Q(1, 3) and 1/p == Q(2, 3)
fail = batch + max(clip, mu) + q - mu
second = q + 2*z
assert fail == -3 and -H < 2*mu and 2*mu-rate == 1
assert second > clip*(2-p) and rate == -12
print('p, m, K, delta, T exponent:', p, m, K, delta, H)
print('Z, count, mean exponents:', z, -q, mu)
print('b, lambda, gamma, eta exponents:', batch, clip, server, local)
print('log powers:', -log_rate, 1/p, log_rate)
print('Markov, lower, shift, rate powers:', fail, 2*mu, -H, rate)
print('variance powers:', second, 2*mu, 'lemma coefficient:', 3*sigma_p)

for root in (2, 4, 16, 128):
    N = root**2
    T = N**H
    count = root**int(-2*q)
    prob = Q(1, count)
    Z = N**z
    a = prob*Z
    assert count**2 == N**33 and a == Q(1, root**11)
    law = [(0, 1-prob), (Z, prob)]
    assert 0 < prob < 1 and sum(w for _, w in law) == 1
    assert sum(w*(v-a) for v, w in law) == 0
    gap = sum(w*(Q(1, 2)+v-a) for v, w in law)
    assert gap == Q(1, 2) and 0 < a < 1
    # |v-a|^p <= v^p + a^p for nonnegative v,a. Check cubes exactly.
    assert all(abs(v-a)**3 <= max(v**3, a**3) for v, _ in law)
    assert prob**2 * Z**3 == 1 and a**3 <= (sigma_p-1)**2
    b = N**int(batch)
    rho = max(log(4*T/delta), 1)
    lam = N**int(clip)/rho**float(1/(2*p))
    gamma = N**int(server)/rho**float(log_rate)
    eta = root**int(2*local)*log(T/delta)**float(1/p)
    assert b >= 1 and 2 <= lam <= N**4 and 0 < m*gamma <= 1 and eta > 0
    assert m*gamma*lam <= 1  # even the first updated gap is at most 1/2
    radius = 8
    assert radius-4*gap*L1 >= 0
    assert (radius-4*gap*L1)**2 >= 16*(gap**2*L1**2+L0*gap)
    # Piecewise affine clean-batch bound: check all knots and tail slopes.
    def c(u):
        return max(-lam, min(lam, u))
    knots = [a-lam, 0, a+lam]
    assert all(c(x-a) <= abs(x)-a for x in knots)
    assert 1-m*gamma*c(1-a) <= 1
    # Slopes of x - m gamma c(x-a) are 1 outside and 1-m gamma inside.
    assert min(1, 1-m*gamma) >= 0
    # With lambda/a in (0,1), the normalized clean direction at
    # |x|/a = 0, 1-lambda/a, 1, 1+lambda/a is -1,-1,0,1.
    # The slack is affine in lambda/a, so check its endpoints.
    for r in (0, 1):
        for u, direction in zip((0, 1-r, 1, 1+r), (-1, -1, 0, 1)):
            assert direction <= 2*u-1
    assert 4*b*prob <= delta and a*(Q(1, 2)-delta) == a/4
    assert (a/4)**2-Q(1, T) > 0
    var = sum(w*(v-a)**2 for v, w in law)/b
    assert var == (root**11-Q(1, N**11))/b
    rhs = 3*sigma_p*lam**float(2-p)/b
    assert var > Q(3*sigma_p*N**2, b) >= rhs
    markov = 2*(lam+a)*b*prob/a
    upper = 2*(N**4+a)*b*prob/a
    assert markov <= upper <= Q(4, N**3) <= delta
    lower = (a/2)**2-Q(1, T)
    assert lower == Q(1, 4*N**11)-Q(1, N**30) > 0
    scale = (m*K*T)**float((2-2*p)/d)*log(T/delta)**float(log_rate)
    ratio = lower/scale
    assert isclose(ratio, (N/4-N**(-18))*m**float(2/d*(p-1))/log(T/delta)**float(log_rate))
    print('N, variance, lemma RHS, failure bound, lower/rate:', N, var, rhs, markov, ratio)
assert ratio > 1 and 1-markov > delta

# Repair: b of order S^(2/(3(3p-2))), S = mKT, the other orders as printed.
# Exponents of S for fixed m, K. Times 3p-2 they are affine in p, so the
# comparisons at p = 1 and p = 2 cover the whole range (1,2].
for e in (Q(1), Q(2)):
    f = 3*e-2
    old_b, new_b = (2*e-2)/(3*f), 2/(3*f)
    clip_e, server_e, local_e = 1/(3*f), -e/f, -5*e/(4*f)
    goal = (2-2*e)/f
    assert new_b >= old_b
    # The squared bias (b lambda)^(2-2p) and 1/(gamma S) have the order of
    # the rate, also in the power of log(4T/delta).
    assert new_b+clip_e == 1/f and -server_e-1 == goal
    assert (2-2*e)*(-1/(2*e)) == (e-1)/e
    # v = lambda^(2-p) b^(1-p) bounds the variance after clipping. Lower order:
    # gamma v, v/S, lambda/S, gamma lambda^2/S and the drift (eta lambda)^2.
    v = (2-e)*clip_e+(1-e)*new_b
    others = (server_e+v, v-1, clip_e-1, server_e+2*clip_e-1, 2*(local_e+clip_e))
    assert max(others) < goal and server_e+clip_e < 0
    print('repair: p, b, rate, largest other exponent:', e, new_b, goal, max(others))
print('OK')
