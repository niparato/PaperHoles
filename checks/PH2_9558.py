from fractions import Fraction as F
from math import erfc, exp, fsum, log, pi, sqrt

print('Theorem 4.2 (p. 4), Eqs. (1), (5), (8), (12), (28), (30), (34), (35), p. 18')
r, gamma, eta = log(2), F(1, 2), 1   # reward on {y > 0}, discount, KL weight
assert 0 < r < 1 and 0 < gamma < 1 and eta > 0


def phi(x):
    return exp(-x*x/2) / sqrt(2*pi)


def Phi(x):
    return erfc(-x / sqrt(2)) / 2


def mean(f, n=4096):
    """E f(X) for X ~ N(0,1), Simpson rule on [-12, 12]."""
    h = 24 / n
    return fsum((1 if i in (0, n) else 4 if i % 2 else 2) * h / 3
                * phi(-12 + i*h) * f(-12 + i*h) for i in range(n + 1))


# The forward step a^n = sqrt(1-b) a^(n-1) + sqrt(b) noise keeps N(0,1).
# Bayes' rule gives the reverse kernel N(sqrt(1-b) a^n, b).
for b in (0.5, 1 - sqrt(0.5)):
    for x in (-1.3, 0.4, 2.0):
        for y in (-0.7, 1.1):
            bayes = phi((x - sqrt(1-b)*y) / sqrt(b)) * phi(y) / phi(x)
            assert abs(bayes - phi((y - sqrt(1-b)*x) / sqrt(b))) < 1e-12


def action_given_noise(betas, variances):
    """(k, s) with Y | X=x ~ N(sqrt(k) x, s), for kernels N(sqrt(1-beta_n) a^n, variance_n)."""
    k, s = 1, 0
    for b, v in zip(betas, variances):
        k, s = k * (1 - b), s + k * v
    return k, s


def p_star(k, s):
    """Arbitrary kernels: p*(Y>0) = E[2U/(1+U)] with U = P(Y>0 | X)."""
    def u(x):
        return Phi(sqrt(k / s) * x)
    assert abs(mean(u) - 1/2) < 1e-12
    return mean(lambda x: 2 * u(x) / (1 + u(x)))


closed = 2 - 2*log(2)
for betas in ([0.5], [1 - sqrt(0.5)] * 2):   # one and two steps with abar_N = 1/2
    k, s = action_given_noise(betas, betas)
    assert abs(k - 1/2) < 1e-12 and abs(k + s - 1) < 1e-12
    assert abs(p_star(k, s) - closed) < 1e-10
pi_star = 2 * F(1, 2) / (1 + F(1, 2))
assert pi_star == F(2, 3) and closed < pi_star
print(f'arbitrary kernels: p*(Y>0) = {closed:.4f}, pi*(Y>0) = {pi_star}')

gaps = [2/3 - p_star(a, 1 - a) for a in (0.9, 0.5, 0.1, 0.01, 0.001)]
assert min(gaps) > 0 and gaps == sorted(gaps, reverse=True)
print('gap 2/3 - p*(Y>0) for abar_N = 0.9, 0.5, 0.1, 0.01, 0.001:', *(f'{g:.6f}' for g in gaps))

# Exact variances of Eq. (8), two steps with beta = 1/2 and the same means.
abar, exact = F(1), []
for b in [F(1, 2)] * 2:
    prev, abar = abar, abar * (1 - b)
    exact.append(b * (1 - prev) / (1 - abar))
k, s = action_given_noise([F(1, 2)] * 2, exact)
assert exact == [0, F(1, 3)] and p_star(k, s) < 2/3 - 0.05
print(f'exact variances {exact[0]} and {exact[1]}: p*(Y>0) = {p_star(k, s):.4f}')


# Gaussian kernels with free means, N = 1 and variance 1/2.
def g(m):
    return r * Phi(sqrt(2) * m)


def gp(m):
    return r * sqrt(2) * phi(sqrt(2) * m)


assert 2 * r * phi(1) < 2   # maximum of |g''|


def optimum(x):
    m = x / sqrt(2)
    for _ in range(30):   # contraction by the curvature bound
        m = x / sqrt(2) + gp(m) / 2
    assert abs(2 * (m - x / sqrt(2)) - gp(m)) < 1e-14
    return m


D = mean(optimum)
slope = mean(lambda x: gp(optimum(x))) - D
assert D > 0 and abs(slope - D) < 1e-12


def gain(t):   # change of the per-step objective of Eq. (1) when m becomes m + t
    return mean(lambda x: g(optimum(x) + t) - g(optimum(x))) - t*D - t*t/2


assert gain(0.1) > 0 and abs((gain(1e-4) - gain(-1e-4)) / 2e-4 - slope) < 1e-7
print(f'Gaussian kernels: D = {D:.4f}, derivative of J at t = 0: {slope:.4f}')


def density(y):   # density of Y under the Gaussian optimum; that of pi* doubles at 0
    return mean(lambda x: sqrt(2) * phi(sqrt(2) * (y - optimum(x))))


assert abs(density(1e-9) - density(-1e-9)) < 1e-8 and abs(r * density(0) - 2*D) < 1e-12

# Forward process of the proof, started from pi* = e^R nu / (3/2).
start = (2*phi(0) - phi(0)) / (3/2)
end = sqrt(1/2) * start
assert abs(start - 2 / (3*sqrt(2*pi))) < 1e-15 and abs(end - 1 / (3*sqrt(pi))) < 1e-15
print(f'forward process of the proof: mean {start:.4f}, terminal mean {end:.4f}, prior mean 0')

# Repair: X and Y independent.
assert abs(p_star(0, 1) - 2/3) < 1e-12
print('X and Y independent: p*(Y>0) = 2/3')
print('OK')
