# Theorem 5.1 (p.5): df(kappa)=tr(K (K+lam I+kappa G)^-1) strictly decreasing,
# residual ||y-K alpha||^2 strictly increasing, alpha=(K+lam I+kappa G)^-1 y (eq.26),
# G from eq.27 with the Gaussian kernel. Search small datasets for a decrease of the residual.
import numpy as np


def gauss(X, ell):
    D2 = ((X[:, None, :] - X[None, :, :]) ** 2).sum(-1)
    return np.exp(-D2 / (2 * ell ** 2))


def gmat(X, ell):
    # grad_x k(x, x_j) at x = x_i : -(x_i - x_j)/ell^2 * k(x_i, x_j); Ji is p x n
    K = gauss(X, ell)
    n, p = X.shape
    G = np.zeros((n, n))
    for i in range(n):
        Ji = (-(X[i][:, None] - X.T) / ell ** 2) * K[i][None, :]
        G += Ji.T @ Ji
    return G


def curves(X, y, ell, lam, kap):
    K = gauss(X, ell)
    G = gmat(X, ell)
    n = len(y)
    res, df = [], []
    for k in kap:
        A = K + lam * np.eye(n) + k * G
        a = np.linalg.solve(A, y)
        res.append(float(np.sum((y - K @ a) ** 2)))
        df.append(float(np.trace(K @ np.linalg.inv(A))))
    return np.array(res), np.array(df), K, G


def main():
    kap = np.concatenate([[0.0], np.logspace(-4, 4, 400)])
    rng = np.random.default_rng(0)
    found = None
    for trial in range(2000):
        X = rng.normal(size=(3, 1))
        y = rng.choice([-1.0, 1.0], size=3)
        res, df, K, G = curves(X, y, 1.0, 0.1, kap)
        if np.diff(res).min() < -1e-6 * max(1.0, res.max()):
            found = (X, y, res, df)
            break
    print("trial", trial, "found", found is not None)
    if found:
        X, y, res, df = found
        print("X", X.ravel(), "y", y)
        i = int(np.argmax(res))
        print("res(0)=%.6f max res=%.6f at kappa=%.4g" % (res[0], res.max(), kap[i]))
        j = int(np.argmin(np.diff(res)))
        print("largest drop kappa=%.4g (%.6f) -> %.4g (%.6f)" % (kap[j], res[j], kap[j + 1], res[j + 1]))
        print("df monotone decreasing:", bool(np.all(np.diff(df) <= 1e-12)))


if __name__ == "__main__":
    main()
