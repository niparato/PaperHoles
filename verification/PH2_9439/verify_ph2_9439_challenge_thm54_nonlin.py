# Side check for the challenge of Theorem 5.4: the most generous repair would be
# "penalty-only flow, v = current top eigenvector of F", i.e. lambda_max(F) non-increasing.
# In linear regression F is rank one (all g_i are parallel to w), so lambda_max(F) = tr F = penalty,
# which the penalty flow always decreases.  Here: a small nonlinear model with several points,
# f(x) = a1 tanh(b1.x) + a2 tanh(b2.x), x in R^2, L = (f - y)^2 / 2, g = grad_x L.
# Exact derivatives with sympy; d lambda_max/dt at t = 0 = u^T Fdot u (u = top eigenvector, simple).
import numpy as np
import sympy as sp

a1, a2, b11, b12, b21, b22, x1, x2, yy = sp.symbols('a1 a2 b11 b12 b21 b22 x1 x2 y', real=True)
params = [a1, a2, b11, b12, b21, b22]
f = a1 * sp.tanh(b11 * x1 + b12 * x2) + a2 * sp.tanh(b21 * x1 + b22 * x2)
L = (f - yy) ** 2 / 2
g = sp.Matrix([sp.diff(L, x1), sp.diff(L, x2)])
Dg = g.jacobian(sp.Matrix(params))
pen = g.dot(g) / 2
f_g = sp.lambdify(params + [x1, x2, yy], g, 'numpy')
f_Dg = sp.lambdify(params + [x1, x2, yy], Dg, 'numpy')
f_dpen = sp.lambdify(params + [x1, x2, yy], [sp.diff(pen, p) for p in params], 'numpy')
f_dL = sp.lambdify(params + [x1, x2, yy], [sp.diff(L, p) for p in params], 'numpy')

rng = np.random.default_rng(11)
found_pen, found_full, tried = 0, 0, 0
example = None
for trial in range(3000):
    w = rng.normal(size=6)
    Xs = rng.normal(size=(3, 2))
    Ys = rng.normal(size=3)
    args = [list(w) + [X[0], X[1], y] for X, y in zip(Xs, Ys)]
    G = [np.array(f_g(*a), dtype=float).ravel() for a in args]
    D = [np.array(f_Dg(*a), dtype=float) for a in args]
    F = sum(np.outer(gi, gi) for gi in G) / 3
    lam, U = np.linalg.eigh(F)
    if lam[-1] - lam[-2] < 1e-3 * max(lam[-1], 1e-12):
        continue
    tried += 1
    u = U[:, -1]
    wdot_pen = -np.mean([np.array(f_dpen(*a), dtype=float) for a in args], axis=0)
    wdot_full = wdot_pen - np.mean([np.array(f_dL(*a), dtype=float) for a in args], axis=0)
    for wdot, tag in ((wdot_pen, 'pen'), (wdot_full, 'full')):
        gdot = [Di @ wdot for Di in D]
        Fdot = sum(np.outer(gd, gi) + np.outer(gi, gd) for gd, gi in zip(gdot, G)) / 3
        dlam = u @ Fdot @ u
        if dlam > 1e-9 * max(lam[-1], 1e-12):
            if tag == 'pen':
                found_pen += 1
                if example is None:
                    Amin = min(np.linalg.eigvalsh(Di @ Di.T)[0] for Di in D)
                    example = (w.round(3), Xs.round(3), Ys.round(3), lam[-1], dlam, np.trace(Fdot), Amin)
            else:
                found_full += 1
print('random cases with a simple top eigenvalue:', tried)
print('penalty-only flow: d lambda_max(F)/dt > 0 in', found_pen, 'cases')
print('full J flow      : d lambda_max(F)/dt > 0 in', found_full, 'cases')
if example:
    w, Xs, Ys, lmax, dlam, dtr, Amin = example
    print('first penalty-only example: w =', w, '\n  X =', Xs.tolist(), ' y =', Ys.tolist())
    print('  lambda_max(F) = %.6g, d lambda_max/dt = %.6g, d trF/dt = %.6g, min_x lambda_min(A) = %.6g'
          % (lmax, dlam, dtr, Amin))
