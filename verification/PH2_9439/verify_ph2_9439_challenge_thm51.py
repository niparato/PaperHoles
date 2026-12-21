# Challenge of Theorem 5.1 (p.5) and Theorem B.5 (p.13), written independently of thm51_*.py / thm_b5_ell.py.
# Thm 5.1: alpha = (K + lam I + kappa G)^{-1} y (26), G = sum_i (grad_x k(x_i, X))^T (grad_x k(x_i, X)) (27),
#   df(kappa) = tr(K (K + lam I + kappa G)^{-1}) (28) strictly decreasing, ||y - K alpha||^2 strictly increasing.
# Thm B.5: df(l) = tr(K_l (K_l + lam I)^{-1}) strictly decreasing in l, training residual strictly increasing.
import mpmath as mp

mp.mp.dps = 40


def gram(xs, ell):
    n = len(xs)
    return mp.matrix([[mp.e ** (-(xs[i] - xs[j]) ** 2 / (2 * ell ** 2)) for j in range(n)] for i in range(n)])


def Gmat(xs, ell):
    # 1-D inputs: d/dx k(x, x_j) at x = x_i is -(x_i - x_j)/ell^2 k(x_i, x_j); D_i is the 1 x n row.
    n = len(xs)
    K = gram(xs, ell)
    G = mp.zeros(n, n)
    for i in range(n):
        D = [-(xs[i] - xs[j]) / ell ** 2 * K[i, j] for j in range(n)]
        for a in range(n):
            for b in range(n):
                G[a, b] += D[a] * D[b]
    return G


def resid_df(K, M, y):
    n = K.rows
    alpha = mp.lu_solve(M, y)
    r = y - K * alpha
    res = sum(r[i] ** 2 for i in range(n))
    df = sum((K * mp.inverse(M))[i, i] for i in range(n))
    return res, df


xs = [mp.mpf('-0.6'), mp.mpf(0), mp.mpf('1.5')]
y = mp.matrix([mp.mpf(-2), mp.mpf('0.3'), mp.mpf(-2)])
lam, ell = mp.mpf('0.8'), mp.mpf(1)
K, G = gram(xs, ell), Gmat(xs, ell)
I = mp.eye(3)
print('Theorem 5.1 example: Gaussian kernel l=1, x =', [float(v) for v in xs], 'y =', [float(v) for v in y], 'lam = 0.8')
print('  eigenvalues of K:', [mp.nstr(e, 8) for e in mp.eig(K)[0]], ' of G:', [mp.nstr(e, 8) for e in mp.eig(G)[0]])
for kap in ['0', '0.25', '0.5', '1', '2', '4', '16', '100', '1e6']:
    res, df = resid_df(K, K + lam * I + mp.mpf(kap) * G, y)
    print('  kappa=%-6s residual=%s  df=%s' % (kap, mp.nstr(res, 12), mp.nstr(df, 10)))
d = mp.diff(lambda k: resid_df(K, K + lam * I + k * G, y)[0], 0)
print('  d residual / d kappa at kappa = 0 :', mp.nstr(d, 12))
# Analytic derivative at 0 for an independent check: r = y - K M^{-1} y, dr/dk = K M^{-1} G M^{-1} y.
M0 = K + lam * I
a0 = mp.lu_solve(M0, y)
r0 = y - K * a0
dr = K * mp.lu_solve(M0, G * a0)
print('  analytic 2 r.dr at 0               :', mp.nstr(2 * sum(r0[i] * dr[i] for i in range(3)), 12))

# Linear kernel check of Remark 5.3: G should be n K, so (26) becomes ((1 + n kappa) K + lam I) alpha = y.
X2 = [[mp.mpf('0.3'), mp.mpf(1)], [mp.mpf(-1), mp.mpf('0.5')], [mp.mpf(2), mp.mpf('-0.7')]]
Kl = mp.matrix([[sum(X2[i][t] * X2[j][t] for t in range(2)) for j in range(3)] for i in range(3)])
Gl = mp.zeros(3, 3)
for i in range(3):
    # grad_x k(x, x_j) = x_j for every i, so D_i = [x_1 ... x_n] (2 x n)
    for a in range(3):
        for b in range(3):
            Gl[a, b] += sum(X2[a][t] * X2[b][t] for t in range(2))
print('Linear kernel: max |G - nK| =', mp.nstr(max(abs((Gl - 3 * Kl)[i, j]) for i in range(3) for j in range(3)), 5))

# Theorem B.5 (length scale): constant target, residual should "strictly increase" in l.
y1 = mp.matrix([1, 1, 1])
print('Theorem B.5 example: same x, y = (1,1,1), lam = 0.8')
for l in ['0.1', '0.5', '1', '2', '5', '50']:
    Kl_ = gram(xs, mp.mpf(l))
    res, df = resid_df(Kl_, Kl_ + lam * I, y1)
    print('  l=%-4s residual=%s  df=%s' % (l, mp.nstr(res, 10), mp.nstr(df, 10)))
