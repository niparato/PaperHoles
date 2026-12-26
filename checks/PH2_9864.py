from fractions import Fraction as F
import numpy as np


def iterate(G, a, U, X, phi, lam, polar, solve19=False):
    """One iteration of Algorithm 1 (p. 11) for matrices X_t and the AR(1) model, real data.

    solve19=False uses (20) and (21); solve19=True uses the exact minimizer of (19)."""
    T = len(X)
    r = sum((G[t - 1] * G[t]).sum() for t in range(1, T))
    R = sum((G[t - 1] ** 2).sum() for t in range(1, T))
    a = (r + lam / 2 * a) / (R + lam / 2)                                                     # (12)
    U1 = polar(sum(x @ U[1] @ g.T for x, g in zip(X, G)) + lam / (2 * phi) * U[0])            # (17), (22), m = 1
    U2 = polar(sum(x.T @ U1 @ g for x, g in zip(X, G)) + lam / (2 * phi) * U[1])              # (17), (22), m = 2
    new = []
    for t in range(T):
        num, den = phi * (U1.T @ X[t] @ U2) + lam / 2 * G[t], phi + lam / 2                   # (20)
        if t > 0:
            num, den = num + a * new[t - 1], den + 1                                          # (21)
        if solve19 and t + 1 < T:
            num, den = num + a * G[t + 1], den + a ** 2                                       # residual of the next core
        new.append(num / den)
    return new, a, [U1, U2]


def objective(G, a, U, X, phi):
    """F of (10) for p = 1."""
    return (sum(((G[t] - a * G[t - 1]) ** 2).sum() for t in range(1, len(X)))
            + phi * sum(((g - U[0].T @ x @ U[1]) ** 2).sum() for g, x in zip(G, X)))


def diag(*d):
    return np.array([[F(d[i]) if i == j else F(0) for j in range(len(d))] for i in range(len(d))], dtype=object)


# Data and start, exact fractions.
phi, lam = F(1), F(2)
X = [diag(1, 0, 0), diag(1, 1, 0)]
E = diag(1, 1, 1)[:, :2]
start = [E.T @ x @ E for x in X]
assert phi > 0 and lam > 0 and 1 < len(X) and E.shape == (3, 2) and (E.T @ E == diag(1, 1)).all()
assert (start[0] == diag(1, 0)).all() and (start[1] == diag(1, 1)).all()
found = []


def polar_E(W):
    """Certifies that E is the polar factor L R^H of W: W = E S with S diagonal and positive."""
    S = E.T @ W
    assert (W == E @ S).all() and S[0, 1] == S[1, 0] == 0 and S[0, 0] > 0 and S[1, 1] > 0
    found.append(S)
    return E


# One iteration is affine in (alpha, x, y) here, so a grid of values proves the three formulas.
grid = [F(0), F(1, 2), F(1), F(3)]
Q = np.array([[F(1, 2), F(1, 2)], [F(1, 6), F(1, 2)]], dtype=object)  # acts on the errors (alpha-1, x-1)
for al in grid:
    for x in grid:
        for y in grid:
            G, b, _ = iterate([diag(1, 0), diag(x, y)], al, [E, E], X, phi, lam, polar_E)
            assert all((S == diag(2 + x, 1 + y)).all() for S in found[-2:])
            assert b == (x + al) / 2 and (G[0] == diag(1, 0)).all()
            assert (G[1] == diag((b + 1 + x) / 3, (1 + y) / 3)).all()
            assert (np.array([b - 1, G[1][0, 0] - 1]) == Q @ np.array([al - 1, x - 1])).all()
print("(22) = E diag(2+x,1+y); alpha'=(x+alpha)/2, x'=(alpha'+1+x)/3, y'=(1+y)/3")
print('two iterations: factor', max((Q @ Q).sum(axis=1)))
assert max((Q @ Q).sum(axis=1)) == F(5, 6)
for a0 in (F(0), F(1), F(5)):
    G, a, U = start, a0, [E, E]
    for k in range(100):
        G, a, U = iterate(G, a, U, X, phi, lam, polar_E)
    assert max(abs(a - 1), abs(G[1][0, 0] - 1), abs(G[1][1, 1] - F(1, 2))) < F(1, 10 ** 9)

# The limit: gradient in G_1 by central differences, which are exact for a quadratic function.
lim = [diag(1, 0), diag(1, F(1, 2))]
nxt, b, _ = iterate(lim, F(1), [E, E], X, phi, lam, polar_E)
assert b == 1 and all((g == h).all() for g, h in zip(nxt, lim))
f = lambda D: objective([lim[0] + D, lim[1]], F(1), [E, E], X, phi)
unit = lambda i, j: np.array([[F(int((r, c) == (i, j))) for c in range(2)] for r in range(2)], dtype=object)
grad = np.array([[(f(unit(i, j)) - f(-unit(i, j))) / 2 for j in range(2)] for i in range(2)], dtype=object)
print('dF/dG_1 at the limit:', [str(g) for g in grad.ravel()])
assert (grad == diag(0, -1)).all()
print('F at the limit', f(diag(0, 0)), 'after moving G_1 to diag(1,1/4)', f(diag(0, F(1, 4))))
assert f(diag(0, 0)) == F(1, 2) and f(diag(0, F(1, 4))) == F(3, 8)
sub = lambda D: f(D) + lam / 2 * (D ** 2).sum()  # objective of (19) for t = 1 at the limit
best = diag(0, F(1, 6))
assert all(sub(best + s * unit(i, j)) > sub(best) for i in range(2) for j in range(2) for s in (F(1, 100), -F(1, 100)))
assert all(sub(best + unit(i, j)) == sub(best - unit(i, j)) for i in range(2) for j in range(2))
print('(19) for t=1 is solved by diag(1,1/6), (20) returns diag(1,0)')


# Starts near E: derivative of the iteration at the limit in floating point.
def polar(W):
    L, _, Rh = np.linalg.svd(W, full_matrices=False)
    return L @ Rh


Xf, e = [np.diag([1., 0, 0]), np.diag([1., 1, 0])], np.eye(3)[:, :2]


def flat(z):
    G, a, U = iterate([z[:4].reshape(2, 2), z[4:8].reshape(2, 2)], z[8], [z[9:15].reshape(3, 2), z[15:].reshape(3, 2)],
                      Xf, 1., 2., polar)
    return np.concatenate([G[0].ravel(), G[1].ravel(), [a], U[0].ravel(), U[1].ravel()])


z0, h = np.concatenate([[1, 0, 0, 0, 1, 0, 0, .5, 1], e.ravel(), e.ravel()]), 1e-6
J = np.array([(flat(z0 + h * d) - flat(z0 - h * d)) / (2 * h) for d in np.eye(21)]).T
mod = np.sort(np.abs(np.linalg.eigvals(J)))[::-1]
print('largest eigenvalue moduli', mod[:4].round(4), 'bound 0.79')
assert max(abs(mod[:2] - 1)) < 1e-4 and mod[2] < 0.79
for th in (0.3, -1.1):  # rotations of the two core bases give further fixed points
    c, s = np.cos(th), np.sin(th)
    A, B = np.array([[c, -s], [s, c]]), np.array([[c * c - s * s, -2 * s * c], [2 * s * c, c * c - s * s]])
    z = np.concatenate([(A.T @ np.diag([1, 0]) @ B).ravel(), (A.T @ np.diag([1, .5]) @ B).ravel(), [1], (e @ A).ravel(), (e @ B).ravel()])
    assert np.allclose(flat(z), z)


# Repair: exact solution of (19) and the Tucker residual in F give the decrease (32) with R_m < I_m.
def new_objective(G, a, U, X, phi):
    return (sum(((G[t] - a * G[t - 1]) ** 2).sum() for t in range(1, len(X)))
            + phi * sum(((x - U[0] @ g @ U[1].T) ** 2).sum() for g, x in zip(G, X)))


rng = np.random.default_rng(0)
Xr = [rng.normal(size=(4, 3)) for _ in range(5)]
U = [np.linalg.qr(rng.normal(size=(n, 2)))[0] for n in (4, 3)]
G, a = [U[0].T @ x @ U[1] for x in Xr], 0.
for k in range(300):
    G2, a2, U2 = iterate(G, a, U, Xr, 1., 2., polar, solve19=True)
    move = sum(((p - q) ** 2).sum() for p, q in zip(G + U, G2 + U2)) + (a - a2) ** 2
    assert new_objective(G2, a2, U2, Xr, 1.) + move <= new_objective(G, a, U, Xr, 1.) + 1e-9
    G, a, U = G2, a2, U2
print('repair: (32) holds in 300 iterations on random data')
print('OK')
