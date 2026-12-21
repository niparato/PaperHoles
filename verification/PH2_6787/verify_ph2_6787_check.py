# PH2_6787 の確かめ (抽象的な 2 点分布だけ。分子も実験も関係しない純粋な最適化の計算)
#
# Alg.1 (CFO) を、方策 = 終端分布 p とみなして厳密に回す。
#   Eq.8  f_k(x) = r(x) - (rho_k/2) * max(0, c(x) - B - lam_k/rho_k)^2        <- 点ごとの罰則
#   Eq.13 pi_k = argmax_p E_p[f_k] - alpha KL(p||q)   (Gibbs: p ∝ q exp(f_k/alpha)、厳密解)
#   Eq.10 G_k = E_{p_k}[c] - B,  V_k = min{G_k, -lam_k/rho_k}
#   Eq.11 lam_{k+1} = max(lam_min, min(0, lam_k - rho_k G_k))
#   Eq.12 rho_{k+1} = rho_k if (k==1 or V_k <= tau V_{k-1}) else eta rho_k
#
# 目的 F(p) = E_p[r] - alpha KL(p||q) (Eq.5 の目的)、制約 G(p) = E_p[c] - B <= 0
from fractions import Fraction
import math
import numpy as np

A, Bq = 0, 1          # 標本空間 X = {a, b}
q = np.array([0.5, 0.5])   # 事前学習モデル p^pre
r = np.array([0.0, 0.0])   # 報酬は定数 (Eq.6 の「制約つき生成」の部分問題)
c = np.array([0.0, 2.0])   # 制約関数
B = 1.0                    # 上界: E_p[c] <= 1  <=>  p_b <= 1/2
alpha = 1.0
lam_min, rho_init, eta, tau = -10.0, 2.0, 2.0, 0.5


def kl(p, qq):
    return float(sum(pi * math.log(pi / qi) for pi, qi in zip(p, qq) if pi > 0))


def F(p):
    return float(p @ r) - alpha * kl(p, q)


def G(p):
    return float(p @ c) - B


def gibbs(f):
    """max_p E_p[f] - alpha KL(p||q) の厳密な最大化元 (Gibbs の変分原理)"""
    w = q * np.exp((f - f.max()) / alpha)
    return w / w.sum()


def L_main(p, f):
    """主文 Assumption 5.1 (Eq.14) の L: E_p[f_k(x)] - alpha KL  (f_k は点ごと)"""
    return float(p @ f) - alpha * kl(p, q)


def L_appendix(p, rho, lam):
    """付録 Eq.24 の L: F(p) - (rho/2) <G(p) - lam/rho>_+^2  (罰則は期待値に掛かる)"""
    return F(p) - rho / 2 * max(0.0, G(p) - lam / rho) ** 2


def run(K=12):
    lam, rho, Vprev = 0.0, rho_init, None
    hist = []
    for k in range(1, K + 1):
        f = r - rho / 2 * np.maximum(0.0, c - B - lam / rho) ** 2      # Eq.8
        p = gibbs(f)                                                   # Eq.9/13 (厳密 => eps_k = 0)
        Gk = G(p)                                                      # Eq.10
        Vk = min(Gk, -lam / rho)
        hist.append((k, lam, rho, p.copy(), Gk, Vk, F(p)))
        lam_next = max(lam_min, min(0.0, lam - rho * Gk))              # Eq.11
        rho_next = rho if (k == 1 or Vk <= tau * Vprev) else eta * rho  # Eq.12
        lam, rho, Vprev = lam_next, rho_next, Vk
    return hist


if __name__ == "__main__":
    h = run()
    print("k  lam_k  rho_k   p_k(b)    G_k        V_k        F(p_k)")
    for k, lam, rho, p, Gk, Vk, Fp in h[:6]:
        print(f"{k}  {lam:5.2f}  {rho:5.2f}  {p[1]:.6f}  {Gk:+.6f}  {Vk:+.6f}  {Fp:+.6f}")
    print(f"... 12 回目まで同じ (不動点): p_12(b)={h[-1][3][1]:.6f}, rho_12={h[-1][2]}, lam_12={h[-1][1]}")

    pbar = h[-1][3]
    print()
    print(f"極限 pi_bar: p(b)={pbar[1]:.6f}, G={G(pbar):+.6f} -> <G>_+ = {max(0.0, G(pbar)):.6f} (実行可能)")
    print(f"F(pi_bar) = {F(pbar):+.6f}")
    print(f"事前学習モデル q 自身: G(q)={G(q):+.6f} (実行可能), F(q)={F(q):+.6f}")
    print(f"=> Theorem 5.4 の結論 (pi_bar が大域最大化元) は偽: F(q) - F(pi_bar) = {F(q) - F(pbar):+.6f} > 0")

    # Assumption 5.1 (主文 Eq.14) が eps_k = 0 で厳密に成り立つ事を、全部の分布を細かく刻んで確かめる
    f1 = r - rho_init / 2 * np.maximum(0.0, c - B - 0.0 / rho_init) ** 2
    grid = np.linspace(1e-9, 1 - 1e-9, 2_000_001)
    vals = np.array([0.0])  # 下で一括計算
    pb = grid
    pa = 1 - grid
    Lg = pa * f1[0] + pb * f1[1] - alpha * (pa * np.log(pa / q[0]) + pb * np.log(pb / q[1]))
    print()
    print(f"Assumption 5.1 (主文): max_p L = {Lg.max():.9f} @ p(b)={grid[Lg.argmax()]:.6f}; "
          f"アルゴリズムの p_1 での L = {L_main(h[0][3], f1):.9f} -> eps_1 = {Lg.max() - L_main(h[0][3], f1):.2e}")
    # 付録 Assumption E.1 (Eq.24/25) は同じ p_1 で破れている
    LA = np.array([L_appendix(np.array([1 - t, t]), rho_init, 0.0) for t in (0.1, 0.25, pbar[1], 0.5)])
    print(f"Assumption E.1 (付録 Eq.24): L(p_1)={L_appendix(pbar, rho_init, 0.0):+.6f} < L(q)={L_appendix(q, rho_init, 0.0):+.6f} "
          f"-> eps_1 >= {L_appendix(q, rho_init, 0.0) - L_appendix(pbar, rho_init, 0.0):.6f} (0 にできない)")

    # Jensen の差 (Eq.8 の点ごとの罰則 vs Eq.24 の期待値への罰則)
    pen_point = float(pbar @ (rho_init / 2 * np.maximum(0.0, c - B) ** 2))
    pen_exp = rho_init / 2 * max(0.0, G(pbar)) ** 2
    print(f"罰則の差 (p_1 で): E[<c-B>_+^2] 側 = {pen_point:.6f} vs <E[c]-B>_+^2 側 = {pen_exp:.6f}")

    # Theorem E.2 の「|V_k| -> 0」も偽 (V_k は負で一定)
    print()
    print(f"Theorem E.2 の証明の段: rho は有界 (ずっと {rho_init}) なのに |V_k| = {abs(h[-1][5]):.6f} (-> 0 でない)")
    print(f"  (V_k <= tau V_(k-1) は V<0 だと「縮む」の逆: {h[-1][5]:+.6f} <= {tau} * {h[-2][5]:+.6f} = {tau * h[-2][5]:+.6f} は真)")

    # ほかの ρ, α でも同じ事が起きるか
    print()
    print("ほかの母数でも同じ (rho_init, alpha) -> F(q)-F(pi_bar):")
    for ri in (0.5, 1.0, 5.0, 20.0):
        for al in (0.5, 1.0, 2.0):
            globals()['rho_init'], globals()['alpha'] = ri, al
            hh = run(8)
            pb2 = hh[-1][3]
            print(f"  ({ri:4.1f}, {al:3.1f}) -> G={G(pb2):+.4f}, F(q)-F={F(q) - F(pb2):+.6f}, rho_last={hh[-1][2]}")
