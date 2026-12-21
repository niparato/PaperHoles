# 反対尋問: 幾何の式だけを確かめる (単体の体積・球の確率・単位法線・凸包絡)。攻撃の模擬はしない。
import itertools
import math
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog
from scipy.special import gamma, gammainc


def regular_simplex(nv, edge):
    """頂点 nv 個・辺 edge の正則単体を R^{nv} の e_i/sqrt2*edge で作り、(nv-1) 次元の座標に落とす。"""
    P = np.eye(nv) * edge / math.sqrt(2)
    P = P - P.mean(axis=0)
    # 重心を原点にして、張る (nv-1) 次元の正規直交基底で座標を取る
    U, s, Vt = np.linalg.svd(P)
    return P @ Vt[: nv - 1].T


def vol_k(P):
    """k+1 点 P の張る k 次元の体積 (Gram 行列式)。"""
    E = P[1:] - P[0]
    return math.sqrt(abs(np.linalg.det(E @ E.T))) / math.factorial(len(E))


def rho13(n, l, m, sigma):
    """論文の式 (13): sqrt(n+1) Γ(m/2+1) / ((n-1)! l π^{m/2} sqrt2 σ^m)。"""
    return math.sqrt(n + 1) * gamma(m / 2 + 1) / (math.factorial(n - 1) * l * math.pi ** (m / 2) * math.sqrt(2) * sigma ** m)


def ball_vol(m, R):
    return math.pi ** (m / 2) * R ** m / gamma(m / 2 + 1)


print("Theorem 3.4: 正則な (n-1) 次元単体 (頂点 n、辺 l)、m = n-1、σ = 1、EPS = 半径 √2σ の m 次元の球")
print(" n   l      Vol(S)実測    教科書式      (26)の値     本当のρ       式(13)       (13)を≦と読む/≧と読む")
for n, l in [(2, 1), (3, 1), (3, 2), (3, 0.01), (4, 1), (4, 3), (6, 1)]:
    m, sigma = n - 1, 1.0
    S = regular_simplex(n, l)
    v = vol_k(S)
    book = l ** (n - 1) / math.factorial(n - 1) * math.sqrt(n / 2 ** (n - 1))
    v26 = math.sqrt(n + 1) / (math.factorial(n - 1) * l)
    true_rho = v / ball_vol(m, math.sqrt(2) * sigma)
    f13 = rho13(n, l, m, sigma)
    le = "≦は偽" if true_rho > f13 else "≦は真"
    ge = "≧は偽" if true_rho < f13 else "≧は真"
    print(f" {n}  {l:<5}  {v:<12.6g}  {book:<12.6g}  {v26:<11.6g}  {true_rho:<12.6g}  {f13:<11.6g}  {le}/{ge}")
# 辺の長さを変えた時の向き (n=3)
r1, r2 = [vol_k(regular_simplex(3, l)) / ball_vol(2, math.sqrt(2)) for l in (1, 2)]
print(f" n=3: 本当の ρ は l=1→2 で {r1:.4f}→{r2:.4f} (4 倍)、(13) は {rho13(3,1,2,1):.4f}→{rho13(3,2,2,1):.4f} (半分)")
# 小さい単体は球の中に入るので本当の割合は 1 以下
S = regular_simplex(3, 0.01)
print(f" 辺 0.01 の正三角形 (重心が原点) の頂点の最大ノルム = {np.max(np.linalg.norm(S, axis=1)):.5f} < √2 で球の中、(13) = {rho13(3, 0.01, 2, 1):.3f} > 1")
# m > n-1 なら単体の m 次元測度は 0 だが (13) は正
print(f" n=3, m=5, l=1, σ=1: 本当の ρ = 0 (2 次元の三角形の 5 次元測度)、(13) = {rho13(3, 1, 5, 1):.5f}")
print(" 証明の「半径 √2σ で約 95%」: P(||X|| ≤ √2σ) = P(χ²_m ≤ 2) =",
      ", ".join(f"m={m}:{gammainc(m / 2, 1.0):.4f}" for m in (1, 2, 3, 10, 100)))

print()
print("Theorem 3.2 (9): 内接球が単位球の正則単体 (R^n、頂点 n+1) の単位外法線の内積")
for n in (2, 3, 5):
    A = regular_simplex(n + 1, 1.0)  # R^n の正則単体 (重心は原点)
    normals = []
    for i in range(n + 1):
        face = np.delete(A, i, axis=0)
        cen = face.mean(axis=0)
        # 面の法線 = 面の重心 - 対の頂点の向き (正則単体では重心からの向き)
        u = cen / np.linalg.norm(cen)
        # 面に直交か確かめる
        assert np.allclose((face[1:] - face[0]) @ u, 0, atol=1e-10)
        normals.append(u)
    N = np.array(normals)
    gram = N @ N.T
    off = gram[~np.eye(n + 1, dtype=bool)]
    a = (n + 1) / n ** 2
    G9 = (1 + a) * np.eye(n + 1) - a * np.ones((n + 1, n + 1))
    print(f"  n={n}: 実測 <v_i,v_j> = {off.min():.6f}..{off.max():.6f} (−1/n = {-1/n:.6f})、(9) の値 = {-a:.6f}、"
          f"(9) の Gram の最小固有値 = {np.linalg.eigvalsh(G9).min():.6f} (<0 なら実現不能)")

print()
print("Theorem 3.1 (6): 付録の重心座標 B_i = (1/n,...,0,...,1/n) と c_i = n/(n+1)")
for n in (2, 3, 5):
    Bs = [[Fraction(0) if j == i else Fraction(1, n) for j in range(n + 1)] for i in range(n + 1)]
    s = [sum(Fraction(n, n + 1) * B[j] for B in Bs) for j in range(n + 1)]
    s2 = [sum(Fraction(1, n + 1) * B[j] for B in Bs) for j in range(n + 1)]
    print(f"  n={n}: Σ c_i B_i = {s[0]} (全成分) 対 (6) の 1/(n+1) = {Fraction(1, n+1)}; c_i = 1/(n+1) なら {s2[0]}")

print()
print("Theorem 3.3: c_i = 2/3、v = 単位ベクトル 0°,60°,120°")
ang = np.deg2rad([0, 60, 120])
V = np.stack([np.cos(ang), np.sin(ang)], axis=1)
M = sum((2 / 3) * np.outer(v, v) for v in V)
phi = math.exp(-np.linalg.norm(np.eye(2) - M) ** 2 / (2 * (1 / (2 * math.pi))))
sides = [np.linalg.norm(V[i] - V[j]) for i, j in itertools.combinations(range(3), 2)]
print(f"  Σ c v⊗v = {np.round(M, 12).tolist()}  φ = {phi:.12f}  辺 = {np.round(sides, 6).tolist()}  Σ c v = {np.round((2/3) * V.sum(axis=0), 6).tolist()}")

print()
print("Theorem 3.5: g = x²+y²、P = [-1,1]²、(x0,y0) = (0,0)、E'(P) = 4 辺 (g は各辺で真に凸)、V'(P) = 空")
ts = np.linspace(-1, 1, 4001)
edges = [np.stack([np.ones_like(ts), ts], 1), np.stack([-np.ones_like(ts), ts], 1),
         np.stack([ts, np.ones_like(ts)], 1), np.stack([ts, -np.ones_like(ts)], 1)]
pts = np.concatenate(edges)
g = (pts ** 2).sum(1)
# 変数 (a, b, c)、max c  s.t.  a x + b y + c ≤ g(x, y) を辺の上の全部の点で
res = linprog(c=[0, 0, -1], A_ub=np.column_stack([pts[:, 0], pts[:, 1], np.ones(len(pts))]), b_ub=g,
              bounds=[(None, None)] * 3, method="highs")
print(f"  (16) の max c = {-res.fun:.6f} (a,b = {np.round(res.x[:2], 6).tolist()})、本当の凸包絡 = g(0,0) = 0")
