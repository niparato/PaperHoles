# Proof of Theorem B.6 (p.14) keeps only the penalty part of the flow: g_dot = -kappa A g (exact
# for one sample). Step (51) claims -2 kappa (v^T g)(v^T A g) <= -2 kappa alpha (v^T g)^2.
# Check with the linear model, one sample x=(1,0), y=1, penalty-only flow w_dot = -kappa d_w^T g g.
import numpy as np
from scipy.integrate import solve_ivp

x = np.array([1.0, 0.0])
y = 1.0
KAPPA = 1.0


def parts(w):
    s = w @ x - y
    g = s * w
    Dg = np.outer(w, x) + s * np.eye(2)
    return g, Dg, Dg @ Dg.T


def rhs(t, w):
    g, Dg, A = parts(w)
    return -KAPPA * Dg.T @ g


w0 = np.array([0.5, 0.5])
g, Dg, A = parts(w0)
# pick the unit v maximising the initial growth rate of (v^T g)^2
th = np.linspace(0, np.pi, 100001)
V = np.stack([np.cos(th), np.sin(th)], 1)
rate = -2 * KAPPA * (V @ g) * (V @ (A @ g))
v = V[np.argmax(rate)]
print("w0", w0, "g", g, "A", A.round(4).tolist(), "eig A", np.linalg.eigvalsh(A).round(4))
print("v", v.round(5), "initial d/dt E_v =", rate.max(), " (A g) =", (A @ g).round(5))
sol = solve_ivp(rhs, (0, 0.3), w0, rtol=1e-12, atol=1e-14, dense_output=True)
alpha = min(v @ parts(sol.sol(t))[2] @ v for t in np.linspace(0, 0.3, 301))
E0 = (v @ g) ** 2
print("min v^T A v on [0,0.3] =", round(alpha, 6))
for t in [0, 0.05, 0.1, 0.2, 0.3]:
    gt = parts(sol.sol(t))[0]
    print("t=%.2f E_v=%.6e trF=%.6e bound=%.6e" % (t, (v @ gt) ** 2, gt @ gt, E0 * np.exp(-2 * KAPPA * alpha * t)))
