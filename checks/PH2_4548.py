from fractions import Fraction as F
from math import cos, pi, sin, sqrt

import numpy as np

print('Theorem 4 (p. 9), bound 2*eps(n) + 10/sqrt(n)')
print('d = 1, one sample point, f(w,z) = w, b = 1, w* = -1, F(w*) = -1')

# The conversion of Section 4.1 for small n, with the maximum in (1) taken over all j.
rng = np.random.default_rng(0)
for n in (2, 10, 100):
    N = 2 * n
    j = np.arange(1, N + 1)
    phi = np.vstack([np.sin(pi * j / (4 * n)), np.cos(pi * j / (4 * n))])
    c = 4 / (2 * sin(pi / (8 * n)) ** 2)  # c = 4b/delta, delta = 1 - cos(pi/(4n))
    W0 = np.zeros((3, N + 1))
    W0[:2, :N] = c * phi
    G = np.zeros((3, N + 1))
    G[:2, :N], G[2, :N] = phi / N, 1 / N
    G[:2, N], G[2, N] = phi.mean(axis=1), 1
    q = np.linalg.norm(G)
    assert (phi >= 0).all() and phi.sum(axis=0).min() >= 1 - 1e-12
    assert abs(q**2 - (1 + 1 / n + (phi.mean(axis=1) ** 2).sum())) < 1e-12 and q**2 > 1.5

    def loss(D):
        Y = (W0 + D)[:, :N] + (W0 + D)[:, [N]]  # W x_i with x_i = e_i + e_(2n+1)
        score = Y[:2].T @ phi + Y[2][:, None]
        assert (score.argmax(axis=1) == np.arange(N)).all()  # the term j = i wins
        return score.max(axis=1).mean() - c

    assert abs(loss(-G / q) + q) < 1e-7
    for _ in range(50):
        D = rng.normal(size=G.shape) * rng.choice([1, 0.03], size=(1, N + 1))
        D *= rng.uniform(0, 1) / np.linalg.norm(D)
        assert abs(loss(D) - (G * D).sum()) < 1e-7
        assert ((D + G / q) ** 2).sum() <= 2 * (loss(D) + q) / q + 1e-6
    print('n = %d: minimizer gives w = -1/q = %.4f, excess 1-1/q = %.4f' % (n, -1 / q, 1 - 1 / q))
    assert 1 - 1 / q > 0.18

# Lead of the term j = i: 4 at Delta = 0; |Delta_i + Delta_m| <= sqrt2 and |phi(i)-phi(j)| <= sqrt2 change it by <= 2.
assert 4 - 2 > 0
# 1 - 1/q > 0.18 for every n, because q^2 > 3/2 and 0.82^2 > 2/3.
assert (1 - F(18, 100)) ** 2 > F(2, 3)
print('excess of the minimizer > 0.18 for every n')

# Projected SGD: step 1/(3 sqrt n), subgradient norm <= 2*sqrt2 < 3, distance to W* <= 1.
n, root = 10**6, 1000
assert root**2 == n and 2 * 2 * 2 < 3 * 3
step = F(1, 3 * root)
eps = 1 / (2 * step * n) + 9 * step / 2
assert eps == F(3, root)
right = 2 * eps + F(10, root)
assert F(8, 100) ** 2 > 2 * eps  # sqrt(2 eps) < 0.08
left = F(18, 100) - F(8, 100)
assert left == F(10, 100) and left > right
print('n = 10^6 = %d: eps = 3/sqrt(n) = %.3f' % (n, eps))
print('left side > %.2f, right side = %.3f' % (left, right))

# Inputs x_i/sqrt2 with the loss y -> l(sqrt2 y): norm one, Lipschitz constant sqrt2*sqrt2 = 2, same values W x_i.
x = np.array([1.0, 1.0])
assert abs(np.linalg.norm(x) - sqrt(2)) < 1e-12 and abs(np.linalg.norm(x / sqrt(2)) - 1) < 1e-12
print('input norm sqrt(2) as printed, 1 after rescaling')

# Repair: phi(s,r) equally spaced on the full circle, sum over r zero for each s; g_s = max of affine maps.
d, M, n = 2, 3, 100
N, b = M * n, 2.0
ang = np.array([2 * pi * (r * M + s) / N for s in range(M) for r in range(n)])
phi = np.vstack([np.sin(ang), np.cos(ang)])
own = np.repeat(np.arange(M), n)
assert max(np.abs(phi[:, own == s].sum(axis=1)).max() for s in range(M)) < 1e-12
c = 4 * b / (1 - cos(2 * pi / N))
A = rng.normal(size=(M, 3, d))
A /= np.linalg.norm(A, axis=2, keepdims=True)
B = rng.uniform(-1, 1, size=(M, 3))
p = np.array([0.6, 0.3, 0.1])


def g(Y):
    return (A @ Y + B[:, :, None]).max(axis=1)  # g_s at each column of Y


def F_mean(w):
    return p @ g(w[:, None])[:, 0]


def lifted(D):
    """L(W0 + D) - c for the law P(s,r) = p_s/n, with the maximum over all pairs."""
    Y12, Y3 = c * phi + D[:2, :N] + D[:2, [N]], D[2:, :N] + D[2:, [N]]
    return (p[own] / n) @ (Y12.T @ phi + g(Y3).T[:, own]).max(axis=1) - c


assert np.abs(B).max() + 1 <= b  # |g_s| <= b on the unit ball
assert sqrt(2) + 2 <= 4
for _ in range(300):
    v = rng.normal(size=d)
    v *= rng.uniform(0, 1) / np.linalg.norm(v)  # any point of the unit ball, so also w*
    Dv = np.zeros((d + 2, N + 1))
    Dv[2:, N] = v
    assert abs(lifted(Dv) - F_mean(v)) < 1e-9  # hence L(W*) <= c + F(w*)
    D = rng.normal(size=Dv.shape)
    D[:, :N] *= rng.uniform(0, 1) / np.linalg.norm(D[:, :N])
    D[:, N] *= rng.uniform(1, 9) / np.linalg.norm(D[:, N])  # most of the budget in the last column
    D /= np.linalg.norm(D)
    assert F_mean(D[2:, N]) - F_mean(v) <= lifted(D) - lifted(Dv) + sqrt(2 / n) + 1e-9
print('repair: F(w)-F(w*) <= L(W)-L(W*) + 4/sqrt(n) on random W of the ball')
print('OK')
