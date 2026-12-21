# Theorem 5.4 (p.5) / B.6 (p.13-14): under gradient flow on J(w) = E L + kappa/2 E||grad_x L||^2,
# E_v(t) = v^T F(w_t) v is claimed non-increasing, and <= E_v(0) exp(-2 kappa alpha t) when
# v^T A v >= alpha, A = d_w g d_w g^T, g = grad_x L.
# Model: linear regression f_w(x) = w^T x, L = (w^T x - y)^2 / 2, so g = (w^T x - y) w,
# d_w g = w x^T + (w^T x - y) I. Empirical expectation over a 2-point dataset.
import numpy as np
from scipy.integrate import solve_ivp

XS = np.array([[1.0, 0.0], [0.0, 1.0]])
YS = np.array([1.0, 1.0])
KAPPA = 1.0


def grad_J(w, data_term=True):
    gr = np.zeros(2)
    for x, y in zip(XS, YS):
        s = w @ x - y
        if data_term:
            gr += s * x
        # d/dw [ (kappa/2) s^2 ||w||^2 ] = kappa (s ||w||^2 x + s^2 w)
        gr += KAPPA * (s * (w @ w) * x + s ** 2 * w)
    return gr / len(YS)


def fisher(w):
    F = np.zeros((2, 2))
    for x, y in zip(XS, YS):
        g = (w @ x - y) * w
        F += np.outer(g, g)
    return F / len(YS)


def amin_v(w, v):
    out = []
    for x, y in zip(XS, YS):
        Dg = np.outer(w, x) + (w @ x - y) * np.eye(2)
        out.append(v @ Dg @ Dg.T @ v)
    return min(out)


def run(w0, data_term, T=0.5):
    sol = solve_ivp(lambda t, w: -grad_J(w, data_term), (0, T), w0, rtol=1e-11, atol=1e-13,
                    dense_output=True)
    return sol


v = np.array([1.0, 1.0]) / np.sqrt(2)
w0 = np.array([0.01, 0.0])
sol = run(w0, True)
ts = [0, 0.05, 0.1, 0.2, 0.3, 0.5]
alpha = min(amin_v(sol.sol(t), v) for t in np.linspace(0, 0.5, 501))
print("full flow on J, w0 =", w0, "v = (1,1)/sqrt2, kappa =", KAPPA)
print("min over t in [0,0.5] and data of v^T A v =", round(alpha, 6))
E0 = v @ fisher(w0) @ v
for t in ts:
    w = sol.sol(t)
    Ev = v @ fisher(w) @ v
    print("t=%.2f w=(%.5f, %.5f) E_v=%.6e bound E_v(0)exp(-2 kappa alpha t)=%.6e" %
          (t, w[0], w[1], Ev, E0 * np.exp(-2 * KAPPA * alpha * t)))
