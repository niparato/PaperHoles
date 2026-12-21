# Check of Theorem 5.1 under the corrected system: minimiser of
#   1/2||y - K a||^2 + lam/2 a^T K a + kappa/2 a^T G a   (penalty on grad_x f, eq.27's G)
# solves (K^2 + lam K + kappa G) a = K y. Paper's eq.26 is (K + lam I + kappa G) a = y.
# Also: for the linear kernel G = n K, so eq.26 gives ((1+n kappa)K + lam I) a = y, not
# K + (lam + c kappa) I as Remark 5.3 says.
import numpy as np
from verify_ph2_9439_thm51_kappa import gauss, gmat

rng = np.random.default_rng(5)
kap = np.concatenate([[0.0], np.logspace(-4, 3, 300)])
best = (0.0, None)
for trial in range(3000):
    n = int(rng.integers(2, 5))
    X = rng.normal(size=(n, int(rng.integers(1, 3)))) * rng.uniform(0.3, 2.0)
    y = rng.normal(size=n)
    lam = float(10 ** rng.uniform(-2, 0.5))
    K, G = gauss(X, 1.0), gmat(X, 1.0)
    res = []
    for k in kap:
        a = np.linalg.solve(K @ K + lam * K + k * G, K @ y)
        res.append(np.sum((y - K @ a) ** 2))
    res = np.array(res)
    drop = (res[0] - res.min()) / res[0]
    if drop > best[0]:
        best = (drop, (X, y, lam, res))
drop, (X, y, lam, res) = best
print("corrected system: best relative drop of residual %.4f" % drop)
if drop > 0:
    print("X", np.round(X, 3).tolist(), "y", np.round(y, 3).tolist(), "lam", round(lam, 4))
    i = int(np.argmin(res))
    print("res(0)=%.6f min=%.6f at kappa=%.4g" % (res[0], res[i], kap[i]))

# linear kernel: G = n K
Xl = rng.normal(size=(4, 2))
Kl = Xl @ Xl.T
Gl = np.zeros((4, 4))
for i in range(4):
    J = Xl.T  # grad_x (x^T x_j) = x_j, columns x_j
    Gl += J.T @ J
print("linear kernel: max|G - nK| =", np.abs(Gl - 4 * Kl).max())
