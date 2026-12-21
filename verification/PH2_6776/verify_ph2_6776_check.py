# PH2_6776 の確かめ (単体と楕円体と凸包絡の幾何だけ。論文の攻撃の手順は組まない・流さない)
import math
import numpy as np
from scipy.optimize import linprog
from scipy.special import gammainc


def regular_simplex_inradius1(n):
    """R^n の正則単体で、内接球が原点中心の単位球の物。外向きの単位法線 u_i (n+1 本) と頂点を返す。"""
    # R^{n+1} の標準基底を中心化して R^n に写す
    E = np.eye(n + 1) - 1.0 / (n + 1)
    # 正規直交基底 (和が 0 の部分空間)
    Q, _ = np.linalg.qr(E[:, :n])
    U = E @ Q  # 各行が R^n の点、和 0
    U /= np.linalg.norm(U, axis=1, keepdims=True)  # 単位法線 u_i
    # 面 i は <u_i, x> = 1。頂点 A_i は i 以外の全部の面の交点
    A = []
    for i in range(n + 1):
        idx = [j for j in range(n + 1) if j != i]
        A.append(np.linalg.solve(U[idx], np.ones(n)))
    return U, np.array(A)


def thm31_32(n):
    U, A = regular_simplex_inradius1(n)
    c = n / (n + 1)
    B = U.copy()  # 内接単位球の接点 = 外向き単位法線
    s_cart = (c * B).sum(axis=0)
    # 重心座標: B_i = sum_k beta_k A_k, sum beta = 1
    M = np.vstack([A.T, np.ones(n + 1)])
    betas = np.array([np.linalg.solve(M, np.append(B[i], 1.0)) for i in range(n + 1)])
    s_bary = (c * betas).sum(axis=0)
    G = U @ U.T
    off = G[~np.eye(n + 1, dtype=bool)]
    # John の条件
    john = np.allclose((c * U.T) @ U, np.eye(n))
    vol = abs(np.linalg.det((A[1:] - A[0]).T)) / math.factorial(n)
    vol_claim = math.sqrt(n ** n * (n + 1) ** (n + 1)) / math.factorial(n)
    # (9) の Gram 行列
    a = (n + 1) / n ** 2
    G9 = (1 + a) * np.eye(n + 1) - a * np.ones((n + 1, n + 1))
    print(f"n={n}: (6) 直交座標の和={np.round(s_cart, 12)}, 重心座標の和={np.round(s_bary, 6)}, 主張=({1 / (n + 1):.4f},...)")
    print(f"      John の条件 Σc u⊗u=I: {john}; <u_i,u_j> 実測 {off.min():.6f}..{off.max():.6f}, -1/n={-1 / n:.6f}, (9) の主張 {-(n + 1) / n ** 2:.6f}")
    print(f"      (9) の値を持つ n+1 本の単位ベクトルの Gram 行列の最小固有値 {np.linalg.eigvalsh(G9).min():.6f} (負なら存在しない)")
    print(f"      (8) 体積 実測 {vol:.6f}, 主張 {vol_claim:.6f}")


def thm33():
    # n=2, c_i = 2/3, 単位ベクトル 0°, 60°, 120°
    th = np.deg2rad([0, 60, 120])
    V = np.stack([np.cos(th), np.sin(th)], axis=1)
    c = 2 / 3
    M = np.eye(2) - c * V.T @ V
    phi = math.exp(-np.sum(M ** 2) / (2 * (1 / (2 * math.pi))))
    d = [np.linalg.norm(V[i] - V[j]) for i, j in ((0, 1), (1, 2), (0, 2))]
    print(f"Thm3.3: 0°,60°,120° の単位ベクトルで φ(V)={phi:.12f}, 三角形の辺 {np.round(d, 6)} (正則でない), Σ c v = {np.round(c * V.sum(axis=0), 6)}")


def thm34():
    def true_vol(n, l):  # (n-1) 次元の正則単体 (頂点 n 個) の体積
        k = n - 1
        return l ** k / math.factorial(k) * math.sqrt((k + 1) / 2 ** k)

    def claim_rho(n, l, m, s):  # (13) を印刷どおり
        return math.sqrt(n + 1) * math.gamma(m / 2 + 1) / (math.factorial(n - 1) * l * math.pi ** (m / 2) * math.sqrt(2) * s ** m)

    def claim_vol26(n, l):  # (26)
        return math.sqrt(n + 1) / (math.factorial(n - 1) * l)

    def ball(m, R):
        return math.pi ** (m / 2) * R ** m / math.gamma(m / 2 + 1)

    for n, l in ((2, 1.0), (3, 1.0), (3, 2.0), (3, 0.01), (4, 1.0)):
        m, s = n - 1, 1.0  # 次元を合わせる (m = n-1)
        tr = true_vol(n, l) / ball(m, math.sqrt(2) * s)
        print(f"Thm3.4 n={n} (頂点), l={l}, m={m}, σ=1: 単体の体積 実 {true_vol(n, l):.6g} / (26) {claim_vol26(n, l):.6g}; "
              f"ρ 実 {tr:.6g} / (13) {claim_rho(n, l, m, s):.6g}")
    # 辺 0.01 の三角形は半径 √2 の円に入るので本当の割合は 1 以下、(13) は 22 を超える
    for m in (1, 2, 10, 100):
        print(f"Thm3.4 半径 √2σ の球の確率 (m={m}): {gammainc(m / 2, 1.0):.4f} (証明は約 95% と言う)")


def thm35():
    # g(x,y)=x^2+y^2 (凸) を P=[-1,1]^2 で。全部の辺で g は真に凸なので E'=全部の辺、V'=空
    # max c s.t. a(x-x0)+b(y-y0)+c <= g(x,y) を辺の上の点で (細かく刻んで LP に)
    x0 = y0 = 0.0
    ts = np.linspace(-1, 1, 2001)
    pts = np.concatenate([np.stack([ts, np.full_like(ts, s)], 1) for s in (-1, 1)] +
                         [np.stack([np.full_like(ts, s), ts], 1) for s in (-1, 1)])
    g = (pts ** 2).sum(1)
    A_ub = np.stack([pts[:, 0] - x0, pts[:, 1] - y0, np.ones(len(pts))], 1)
    res = linprog(c=[0, 0, -1], A_ub=A_ub, b_ub=g, bounds=[(None, None)] * 3)
    print(f"Thm3.5: g=x^2+y^2 on [-1,1]^2, (x0,y0)=(0,0): 問題 (16) の最大の c = {-res.fun:.6f} (a,b={np.round(res.x[:2], 6)}); "
          f"凸な g の凸包絡は g 自身で Conv(0,0) = g(0,0) = 0")


if __name__ == "__main__":
    for n in (2, 3, 5):
        thm31_32(n)
    thm33()
    thm34()
    thm35()
