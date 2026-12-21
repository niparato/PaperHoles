# PH2_4304 の反対尋問の台本 (前の check.py とは別の道で数え直す)。
# (1) Algorithm 2 (Fed-SGM, GD) を行列ごとそのまま回す模擬。C=N=1, K=1, T=1, d=b。
#     出来事 Y = {θ_1 の第 1 座標が閾値より小さい} の確率を D と D' で比べ、
#     P(Y|D) - e^ε P(Y|D') (= δ の下界) を出す。θ_0 は N(0,I) の乱数で敵に知らせない場合も入れる。
# (2) b が大きい所は S=||R e1||^2 の分布で厳密に積分し、b→∞ の極限 (ずれ τ の 2 つのガウス) と比べる。
#     R の成分の「分散 1/b」と「分散 1/√b」(Definition 2.1 の字面) の両方の読み。
# (3) Lemma 2.2 の第 2 の不等式 (上界 α²τ⁴/((α-1)bσ⁴)) を閉じた式で比べる。
import math
import numpy as np
from scipy import stats, integrate

rng = np.random.default_rng(20261221)


def simulate(b, sig2, eps, eta_l=1.0, eta_g=1.0, tau=1.0, init_sd=0.0, trials=20000, var_mode="1/b"):
    """Algorithm 2 を 1 ラウンド回して θ_1[0] を集める。D: 勾配 τ e1、D': 勾配 0。"""
    d = b
    ent_sd = math.sqrt(1.0 / b) if var_mode == "1/b" else math.sqrt(1.0 / math.sqrt(b))
    out = {"D": [], "Dp": []}
    batch = 50
    for name, grad in (("D", tau), ("Dp", 0.0)):
        vals = []
        for _ in range(trials // batch):
            R = rng.normal(0.0, ent_sd, size=(batch, b, d))
            theta0 = rng.normal(0.0, init_sd, size=(batch, d)) if init_sd > 0 else np.zeros((batch, d))
            g = np.zeros((batch, d))
            g[:, 0] = grad  # 損失 <θ,x>, x = τ e1 or 0 の勾配
            # クライアント: 1 歩の SGD → Δ = η_l g → clip(Δ/η_l, τ) = g (ノルム τ 以下)
            delta_hat = g
            z = rng.normal(0.0, math.sqrt(sig2), size=(batch, b))
            sketch = eta_l * (np.einsum("nbd,nd->nb", R, delta_hat) + z)  # ~Δ = η_l SG(Δ̂; R, z)
            agg = sketch  # N=1
            desk = np.einsum("nbd,nb->nd", R, agg)  # R^T ¯~Δ
            theta1 = theta0 - eta_g * desk
            vals.append(theta1[:, 0])
        out[name] = np.concatenate(vals)
    return out


def lower_delta(out, thr, eps):
    pD = np.mean(out["D"] < thr)
    pDp = np.mean(out["Dp"] < thr)
    n = len(out["D"])
    se = math.sqrt(pD * (1 - pD) / n + math.exp(2 * eps) * pDp * (1 - pDp) / n)
    return pD, pDp, pD - math.exp(eps) * pDp, se


delta = 1e-5
print("== (1) Algorithm 2 の模擬 (行列ごと)。σ^2 は式 (5) の下限ちょうど (c4=1, q=1, T=1)")
for b, eps, init_sd, eta_g in [(64, 0.5, 0.0, 1.0), (256, 0.5, 0.0, 1.0), (256, 1.0, 0.0, 1.0), (256, 0.5, 1.0, 100.0)]:
    sig2 = 1.0 * 1.0 * math.log(2 / delta) / (math.sqrt(b) * eps)
    out = simulate(b, sig2, eps, eta_g=eta_g, init_sd=init_sd)
    # 敵の閾値: N(τ,σ²) と N(0,σ²) の尤度比の最適な境 τ/2 + σ²ε/τ を η_g 倍 (θ_0 が 0 なら θ_0 を知っているのと同じ)
    thr = -eta_g * (0.5 + sig2 * eps / 1.0)
    pD, pDp, lo, se = lower_delta(out, thr, eps)
    print(f" b=d={b} ε={eps} σ^2={sig2:.3f} θ0の標準偏差={init_sd} η_g={eta_g}: "
          f"P(Y|D)={pD:.4f} P(Y|D')={pDp:.4f}  P(Y|D)-e^ε P(Y|D')={lo:.4f} (標準誤差 {se:.4f})  約束 δ={delta}")

print()
print("== (2) 厳密な積分 (S = ||R e1||^2)。最適な出来事での hockey-stick")


def hockey_exact(eps, b, sig2, tau=1.0, var_mode="1/b"):
    # 分散 1/b: S ~ χ²_b / b。分散 1/√b: S ~ χ²_b / √b。
    scale = (1.0 / b) if var_mode == "1/b" else (1.0 / math.sqrt(b))
    distS = stats.chi2(b)
    # S の分位点の中点で平均 (b が大きいと S はほぼ一点)
    k = 2000
    u = (np.arange(k) + 0.5) / k
    S = distS.ppf(u) * scale
    sd = np.sqrt(S * sig2)
    lo = min(-10 * sd.max(), (S * tau).min() - 10 * sd.max())
    hi = (S * tau).max() + 10 * sd.max()
    w = np.linspace(lo, hi, 40001)
    p = np.zeros_like(w)
    q = np.zeros_like(w)
    for s, sdv in zip(S, sd):
        p += stats.norm.pdf(w, loc=s * tau, scale=sdv)
        q += stats.norm.pdf(w, loc=0.0, scale=sdv)
    p /= k
    q /= k
    dw = w[1] - w[0]
    e = math.exp(eps)
    return np.sum(np.maximum(p - e * q, 0)) * dw


def hockey_limit(eps, mu):
    # N(mu,1) と N(0,1) の hockey-stick (Balle-Wang の式)
    return stats.norm.cdf(mu / 2 - eps / mu) - math.exp(eps) * stats.norm.cdf(-mu / 2 - eps / mu)


for var_mode in ["1/b", "1/sqrt(b)"]:
    for eps, c4, b in [(0.5, 1, 10**4), (0.5, 1, 10**6), (0.5, 100, 10**8), (1.0, 100, 10**8), (1.0, 10**4, 10**14)]:
        sig2 = c4 * math.log(2 / delta) / (math.sqrt(b) * eps)
        h = hockey_exact(eps, b, sig2, var_mode=var_mode)
        lim = hockey_limit(eps, 1.0 / math.sqrt(sig2)) if var_mode == "1/b" else float("nan")
        print(f" 読み={var_mode} ε={eps} c4={c4} b={b:.0e}: σ^2={sig2:.4g} δ_本当(ε)≥{h:.4f}  (b→∞ の式 {lim:.4f})")

print()
print("== (2b) どの c3, c4 でも: ε=min(c3,0.5) に固定し b=(c4/σ*^2)^2 ... b→∞ で σ^2→0、極限の δ→1")
for c4 in [1, 10, 1000, 10**6]:
    eps = 0.5
    for b in [10**6, 10**10, 10**16]:
        sig2 = c4 * math.log(2 / delta) / (math.sqrt(b) * eps)
        print(f"  c4={c4} b={b:.0e} σ^2={sig2:.3g} 極限の δ={hockey_limit(eps, 1/math.sqrt(sig2)):.4f}")

print()
print("== (3) Lemma 2.2: m=1, τ=σ=1, b=10 (D は ||γ||=τ, D' は 0)")


def renyi_1d(alpha, v1, v2):
    va = alpha * v2 + (1 - alpha) * v1
    if va <= 0:
        return math.inf
    return 0.5 * math.log(v2 / v1) + 0.5 / (alpha - 1) * math.log(v2 / va)


def renyi_quad(alpha, v1, v2):
    f = lambda y: math.exp(alpha * stats.norm.logpdf(y, scale=math.sqrt(v1)) + (1 - alpha) * stats.norm.logpdf(y, scale=math.sqrt(v2)))
    val, _ = integrate.quad(f, -np.inf, np.inf, limit=500)
    return math.log(val) / (alpha - 1)


m, tau, sig, b = 1, 1.0, 1.0, 10
v1 = (m * tau) ** 2 / b + m * sig ** 2
v2 = m * sig ** 2
for alpha in [2, 5, 10, 10.9]:
    print(f"  α={alpha}: 閉じた式 b·D={b*renyi_1d(alpha, v1, v2):.4f}  積分 b·D={b*renyi_quad(alpha, v1, v2):.4f}  論文の上界={alpha**2*tau**4/((alpha-1)*b*sig**4):.4f}")
print(f"  α=11: 閉じた式 {renyi_1d(11, v1, v2)} (αv2+(1-α)v1 = {11*v2-10*v1:.4f} ≤ 0 で積分が発散)")
