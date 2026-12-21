# High-precision check of a rounded counterexample to the residual claim of Theorem 5.1 (p.5).
# Gaussian kernel, ell=1, points in R^1, eq.26: (K + lam I + kappa G) alpha = y, eq.27 for G.
import mpmath as mp

mp.mp.dps = 50
X = [mp.mpf('-0.6'), mp.mpf('0'), mp.mpf('1.5')]
y = mp.matrix([[-2], [mp.mpf('0.3')], [-2]])
lam = mp.mpf('0.8')
ell = mp.mpf(1)
n = 3
K = mp.matrix(n, n)
for i in range(n):
    for j in range(n):
        K[i, j] = mp.e ** (-(X[i] - X[j]) ** 2 / (2 * ell ** 2))
G = mp.matrix(n, n)
for i in range(n):
    # row vector of d/dx k(x, x_j) at x = x_i (p = 1)
    J = [-(X[i] - X[j]) / ell ** 2 * K[i, j] for j in range(n)]
    for a in range(n):
        for b in range(n):
            G[a, b] += J[a] * J[b]


def res(kap):
    A = K + lam * mp.eye(n) + kap * G
    al = mp.lu_solve(A, y)
    r = y - K * al
    return sum(r[i] ** 2 for i in range(n))


def df(kap):
    A = K + lam * mp.eye(n) + kap * G
    M = K * mp.inverse(A)
    return sum(M[i, i] for i in range(n))


print("eig K:", [mp.nstr(v, 8) for v in mp.eigsy(K)[0]])
print("eig G:", [mp.nstr(v, 8) for v in mp.eigsy(G)[0]])
for kap in ['0', '0.5', '1', '2', '4', '8', '16', '100', '1e6']:
    k = mp.mpf(kap)
    print("kappa=%-6s residual=%s  df=%s" % (kap, mp.nstr(res(k), 12), mp.nstr(df(k), 12)))
# derivative of the residual at kappa = 0
print("d residual/d kappa at 0:", mp.nstr(mp.diff(res, mp.mpf(0)), 12))
