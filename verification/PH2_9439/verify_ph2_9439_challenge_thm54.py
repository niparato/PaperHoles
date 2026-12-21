# Challenge of Theorem 5.4 (p.5) / Theorem B.6 (p.13-14), written independently of thm54_*.py.
# Claim: under gradient flow on J(w) = E L(w;x) + (kappa/2) E||grad_x L||^2, for any unit v,
#   E_v(t) = v^T F(w_t) v is non-increasing (F = E[g g^T], g = grad_x L), and if
#   v^T A v >= alpha > 0 with A = (d_w g)(d_w g)^T on the support, E_v(t) <= E_v(0) exp(-2 kappa alpha t).
# Model: linear regression f_w(x) = w.x, L = (w.x - y)^2 / 2 (the paper's linear case, Remark 5.3).
# Gradients are taken symbolically with sympy (no hand formulas), the flow is integrated with scipy.
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

w1, w2, x1, x2, yy = sp.symbols('w1 w2 x1 x2 y', real=True)
W, X = sp.Matrix([w1, w2]), sp.Matrix([x1, x2])
L = (W.dot(X) - yy) ** 2 / 2
g = sp.Matrix([sp.diff(L, x1), sp.diff(L, x2)])          # grad_x L
Dg = g.jacobian(W)                                         # d_w g (2x2: input dim x param dim)
A = Dg * Dg.T
pen = g.dot(g) / 2


def build(data, kappa, data_term):
    """Return numeric functions for wdot(w), F(w), A_list(w) and the exact symbolic E_v, wdot."""
    Jsym = 0
    for (a, b), yv in data:
        sub = {x1: a, x2: b, yy: yv}
        Jsym += ((L if data_term else 0) + kappa * pen).subs(sub)
    Jsym = Jsym / len(data)
    wdot_sym = -sp.Matrix([sp.diff(Jsym, w1), sp.diff(Jsym, w2)])
    Fsym = sp.zeros(2, 2)
    for (a, b), yv in data:
        gi = g.subs({x1: a, x2: b, yy: yv})
        Fsym += gi * gi.T
    Fsym = Fsym / len(data)
    Asyms = [A.subs({x1: a, x2: b, yy: yv}) for (a, b), yv in data]
    f_wdot = sp.lambdify((w1, w2), list(wdot_sym), 'numpy')
    f_F = sp.lambdify((w1, w2), Fsym, 'numpy')
    f_A = [sp.lambdify((w1, w2), As, 'numpy') for As in Asyms]
    return wdot_sym, Fsym, Asyms, f_wdot, f_F, f_A


def exact_dEv_dt0(wdot_sym, Fsym, w0, v):
    Ev = (sp.Matrix(v).T * Fsym * sp.Matrix(v))[0, 0]
    d = sp.diff(Ev, w1) * wdot_sym[0] + sp.diff(Ev, w2) * wdot_sym[1]
    sub = {w1: w0[0], w2: w0[1]}
    return sp.nsimplify(Ev.subs(sub)), sp.simplify(d.subs(sub))


def run_case(name, data, kappa, data_term, w0, v_exact, T, ts):
    print('=' * 70)
    print(name)
    wdot_sym, Fsym, Asyms, f_wdot, f_F, f_A = build(data, kappa, data_term)
    Ev0, dEv0 = exact_dEv_dt0(wdot_sym, Fsym, w0, v_exact)
    v = np.array([float(c) for c in v_exact])
    print('  w0 =', w0, ' v =', [str(c) for c in v_exact], ' kappa =', kappa, ' data term:', data_term)
    print('  exact E_v(0) =', Ev0, '  exact dE_v/dt(0) =', dEv0, '=', float(dEv0))
    sol = solve_ivp(lambda t, w: np.array(f_wdot(*w), dtype=float), (0, T),
                    np.array([float(c) for c in w0]), rtol=1e-12, atol=1e-14, dense_output=True)
    grid = np.linspace(0, T, 2001)
    alpha_v = min(min(float(v @ np.array(fa(*sol.sol(t)), dtype=float) @ v) for fa in f_A) for t in grid)
    lam_min = min(min(float(np.linalg.eigvalsh(np.array(fa(*sol.sol(t)), dtype=float))[0]) for fa in f_A)
                  for t in grid)
    print('  min over t in [0,T] and data of v^T A v   =', round(alpha_v, 6))
    print('  min over t in [0,T] and data of lambda_min(A) =', round(lam_min, 6))
    E0 = float(v @ np.array(f_F(*sol.sol(0.0)), dtype=float) @ v)
    for t in ts:
        w = sol.sol(t)
        Fm = np.array(f_F(*w), dtype=float)
        Ev = float(v @ Fm @ v)
        print('  t=%.3f w=(%.6f, %.6f) E_v=%.6e  bound(32)=%.6e  trF=%.6e  lam_max(F)=%.6e' %
              (t, w[0], w[1], Ev, E0 * np.exp(-2 * kappa * alpha_v * t), np.trace(Fm),
               np.linalg.eigvalsh(Fm)[-1]))
    return f_F, f_A, Fsym, Asyms


half = sp.Rational(1, 2)
D2 = [((1, 0), 1), ((0, 1), 1)]
s2 = 1 / sp.sqrt(2)

# Case A: the theorem as printed (flow on all of J), from w0 = 0 (F(0) = 0 so (32) forces E_v = 0).
run_case('A: full J flow, w0 = 0', D2, 1, True, (0, 0), (s2, s2), 0.5, [0, 0.01, 0.1, 0.5])
# Case A2: generic small start (not on a symmetric point).
run_case('A2: full J flow, w0 = (0.03, -0.02)', D2, 1, True, (sp.Rational(3, 100), sp.Rational(-2, 100)),
         (s2, s2), 0.5, [0, 0.05, 0.1, 0.5])

# Case B: the proof's simplification (penalty term only, one data point so gdot = -kappa A g exactly),
# with A positive definite along the whole path, i.e. (31) holds for EVERY unit vector.
D1 = [((1, 0), 1)]
f_F, f_A, Fsym, Asyms = run_case('B: penalty-only flow, 1 point, w0 = (1/5, 1)', D1, 1, False,
                                 (sp.Rational(1, 5), 1), (1, 0), 0.3, [0, 0.05, 0.1, 0.3])
# Loewner claim of B.6 / eq (50): Fdot = -kappa (A F + F A) should be NSD.
w0 = (sp.Rational(1, 5), 1)
Fm = Fsym.subs({w1: w0[0], w2: w0[1]})
Am = Asyms[0].subs({w1: w0[0], w2: w0[1]})
Fdot = -(Am * Fm + Fm * Am)
print('  A(w0) =', Am.tolist(), ' eigenvalues', [sp.nsimplify(e) for e in Am.eigenvals()])
print('  F(w0) =', Fm.tolist())
print('  Fdot(0) = -(AF+FA) =', Fdot.tolist(), ' eigenvalues',
      [float(e) for e in Fdot.eigenvals()])

# Case C: possible repair "v = current top eigenvector of F" with the penalty-only flow and several
# points: is lambda_max(F) non-increasing?  Random search on linear regression in d = 2 and 3.
print('=' * 70)
print('C: penalty-only flow, several points, does lambda_max(F) ever increase at t = 0?')
rng = np.random.default_rng(7)


def num_case(d, n, kappa=1.0):
    Xs = rng.normal(size=(n, d))
    Ys = rng.normal(size=n)
    w = rng.normal(size=d)

    def gs(w):
        r = Xs @ w - Ys
        return r[:, None] * w[None, :]                    # g_i = r_i w

    def wdot(w):
        r = Xs @ w - Ys
        # d/dw (1/2) r^2 ||w||^2 = r ||w||^2 x + r^2 w ; mean over points; penalty only
        return -kappa * np.mean(r[:, None] * (w @ w) * Xs + (r ** 2)[:, None] * w[None, :], axis=0)

    def F(w):
        G = gs(w)
        return G.T @ G / n
    lam, U = np.linalg.eigh(F(w))
    u = U[:, -1]
    eps = 1e-7
    dlam = (np.linalg.eigvalsh(F(w + eps * wdot(w)))[-1] - np.linalg.eigvalsh(F(w - eps * wdot(w)))[-1]) / (2 * eps)
    dtr = (np.trace(F(w + eps * wdot(w))) - np.trace(F(w - eps * wdot(w)))) / (2 * eps)
    gap = lam[-1] - lam[-2]
    return dlam, dtr, gap


cnt = {2: 0, 3: 0}
worst = {}
for d in (2, 3):
    for _ in range(4000):
        dlam, dtr, gap = num_case(d, n=3)
        if gap > 1e-3 and dlam > 1e-6:
            cnt[d] += 1
            if d not in worst or dlam > worst[d][0]:
                worst[d] = (dlam, dtr, gap)
    print('  d=%d: cases with d lambda_max/dt > 0 : %d / 4000 ; largest (dlam, dtr, gap) = %s' %
          (d, cnt[d], worst.get(d)))
