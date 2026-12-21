# Search for the largest relative drop of the training residual in kappa (Theorem 5.1, p.5).
import numpy as np
from verify_ph2_9439_thm51_kappa import curves  # same eq.26/27 construction

kap = np.concatenate([[0.0], np.logspace(-4, 3, 300)])
rng = np.random.default_rng(1)
best = (0.0, None)
for trial in range(3000):
    n = int(rng.integers(2, 5))
    p = int(rng.integers(1, 3))
    X = rng.normal(size=(n, p)) * rng.uniform(0.3, 2.0)
    y = rng.normal(size=n)
    lam = float(10 ** rng.uniform(-2, 0.5))
    res, df, K, G = curves(X, y, 1.0, lam, kap)
    drop = (res[0] - res.min()) / res[0]
    if drop > best[0]:
        best = (drop, (X, y, lam, res))
drop, (X, y, lam, res) = best
print("best relative drop %.4f" % drop)
print("n,p", X.shape, "lam", lam)
print("X", np.round(X, 3).tolist())
print("y", np.round(y, 3).tolist())
i = int(np.argmin(res))
print("res(0)=%.6f  min res=%.6f at kappa=%.4g  res(1000)=%.6f" % (res[0], res[i], kap[i], res[-1]))
