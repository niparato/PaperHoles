# PH2_4304 の確かめ。
# (A) Lemma 2.2 / 2.4: 0 平均のガウス 2 つ (分散比 x^2) の Renyi ダイバージェンスを、論文の上界 α^2 τ^4/((α-1) b σ^4) と比べる。
# (B) Theorem 3.1 (と GD で R_t^T を使う Theorem 2.2): 出力 θ_1 の第 1 座標の射影
#     W = S τ + sqrt(S N) σ Z (S = ||R e1||^2 ~ χ²_b / b) と W' = sqrt(S N) σ Z の hockey-stick ダイバージェンスを数える。
import math
import numpy as np
from scipy import stats, integrate, optimize

def renyi_var(alpha, v1, v2):
    """D_α(N(0,v1) || N(0,v2)) (1 次元)。αv2+(1-α)v1<=0 なら inf。"""
    va = alpha * v2 + (1 - alpha) * v1
    if va <= 0:
        return math.inf
    return 0.5 * math.log(v2 / v1) + 0.5 / (alpha - 1) * math.log(v2 / va)

def renyi_numeric(alpha, v1, v2):
    # 対数で組んでから exp (裾の 0**負 を避ける)
    def f(y):
        lp = stats.norm.logpdf(y, scale=math.sqrt(v1))
        lq = stats.norm.logpdf(y, scale=math.sqrt(v2))
        return math.exp(alpha * lp + (1 - alpha) * lq)
    val, _ = integrate.quad(f, -60, 60, limit=400)
    return math.log(val) / (alpha - 1)

print('== (A) Lemma 2.2: m=1, τ=σ=1, b=10。D は勾配 τ、D\' は勾配 0 (どちらも節の雑音 mσ^2)')
m, tau, sig, b = 1, 1.0, 1.0, 10
v1 = tau ** 2 / b + m * sig ** 2       # SG(γ(D)) の 1 成分の分散
v2 = 0.0 / b + m * sig ** 2            # SG(γ(D')) の 1 成分の分散
print(' 式 (Lemma 2.1) と数値積分の一致 (α=3):', b * renyi_var(3, v1, v2), b * renyi_numeric(3, v1, v2))
for alpha in [2, 5, 10, 10.9, 11, 12]:
    true = b * renyi_var(alpha, v1, v2)
    claim = alpha ** 2 * tau ** 4 / ((alpha - 1) * b * sig ** 4)
    print(f' α={alpha}: 本当の D_α={true:.4f}  論文の上界={claim:.4f}  破れ={true > claim}')
# 証明の α の選び方 α* = 1 + sqrt(1 + bσ^4 log(1/δ0)/τ^4) で、b=1・σ^2=10τ^2・δ0=1e-5
b2, s2, L = 1, 10.0, math.log(1e5)
a_star = 1 + math.sqrt(1 + b2 * s2 ** 2 * L)
print(f' 証明の α*={a_star:.1f}、b=1, σ^2=10: 有限になる α の上限 1/s\' = {1 + b2 * s2:.1f} → D_α* =',
      b2 * renyi_var(a_star, 1.0 / b2 + s2, s2))

print()
print('== (B) Theorem 3.1: C=N=1 (q=1), T=1, K=1, τ=1, δ=1e-5。σ^2 は式 (5) の下限ちょうど')

def hockey(eps, b, sig2, tau=1.0, N=1):
    """max(H(P||Q), H(Q||P)), P=law(Sτ+sqrt(S N σ^2) Z), Q=law(sqrt(S N σ^2) Z)。"""
    # S の分位点で積分 (b が大きいと S はほぼ 1)
    k = 400
    us = (np.arange(k) + 0.5) / k
    S = stats.gamma.ppf(us, a=b / 2, scale=2 / b)
    sd = np.sqrt(S * N * sig2)
    w = np.linspace(-12 * sd.max() - 1, tau * S.max() + 12 * sd.max() + 1, 20001)
    p = np.mean(stats.norm.pdf(w[:, None], loc=S[None, :] * tau, scale=sd[None, :]), axis=1)
    q = np.mean(stats.norm.pdf(w[:, None], loc=0.0, scale=sd[None, :]), axis=1)
    dw = w[1] - w[0]
    e = math.exp(eps)
    return max(np.sum(np.maximum(p - e * q, 0)) * dw, np.sum(np.maximum(q - e * p, 0)) * dw)

delta = 1e-5
for eps in [0.5, 1.0]:
    for c4 in [1, 100, 10000]:
        for k in [0, 2, 4, 6]:
            b = int(c4 ** 2 * 10 ** k)
            sig2 = c4 * 1.0 * math.log(2 / delta) / (math.sqrt(b) * eps)
            h1 = hockey(eps, b, sig2)
            h2 = hockey(2 * eps, b, sig2)
            print(f' ε={eps} c4={c4}: b={b:.0e} σ^2={sig2:.3g}  δ_本当(ε)={h1:.3e}  δ_本当(2ε)={h2:.3e}  破れ(ε)={h1 > delta}  (約束 δ={delta})')
