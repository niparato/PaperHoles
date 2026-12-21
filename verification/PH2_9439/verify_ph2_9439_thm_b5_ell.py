# Theorem B.5 (p.13): for a stationary kernel Gram K_ell, df(ell)=tr(K(K+lam I)^-1) strictly
# decreasing in ell and the training residual ||y - K(K+lam I)^-1 y||^2 strictly increasing.
import numpy as np
import mpmath as mp

mp.mp.dps = 40


def resid_df(X, y, ell, lam):
    n = len(X)
    K = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            K[i, j] = mp.e ** (-(X[i] - X[j]) ** 2 / (2 * ell ** 2))
    A = K + lam * mp.eye(n)
    yhat = K * mp.lu_solve(A, y)
    r = y - yhat
    M = K * mp.inverse(A)
    return sum(r[i] ** 2 for i in range(n)), sum(M[i, i] for i in range(n))


X = [mp.mpf('-0.6'), mp.mpf('0'), mp.mpf('1.5')]
lam = mp.mpf('0.8')
y1 = mp.matrix([[1], [1], [1]])
print("y = (1,1,1), lam = 0.8")
for ell in ['0.1', '0.5', '1', '2', '5', '50']:
    r, d = resid_df(X, y1, mp.mpf(ell), lam)
    print("ell=%-4s residual=%s df=%s" % (ell, mp.nstr(r, 12), mp.nstr(d, 12)))

# random search: is df(ell) monotone for the Gaussian kernel?
rng = np.random.default_rng(3)
viol = 0
for t in range(400):
    n = int(rng.integers(2, 6))
    Xr = rng.normal(size=(n, 2)) * rng.uniform(0.2, 3)
    lamr = 10 ** rng.uniform(-3, 1)
    ells = np.logspace(-1.5, 1.5, 200)
    dfs = []
    for e in ells:
        D2 = ((Xr[:, None, :] - Xr[None, :, :]) ** 2).sum(-1)
        K = np.exp(-D2 / (2 * e ** 2))
        ev = np.linalg.eigvalsh(K)
        dfs.append(np.sum(ev / (ev + lamr)))
    if np.diff(dfs).max() > 1e-10:
        viol += 1
print("random configs with df(ell) increasing somewhere:", viol, "/ 400")
