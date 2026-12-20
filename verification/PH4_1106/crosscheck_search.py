"""PH4_1106: verify_ph4_1106_sharp.py とは別に書いた検算 (mpmath・numpy・scipy)。

使い方: crosscheck_search.py [J|R|JR] [M の列 (J の探索、既定 2,3,4,5)]

R = E[r^dl | h] は論文の式 (4) どおり、観測 i の後の事後で i を予測した確率 m_i と、前の予測 q_i の対数の比を q_i で平均する。
BIG = I(Y; theta | h)、J = R - BIG。単位はビット、eps = 1 - pi(theta*)、k = M - 1。
1. 二値の例 (t = 2^-16) をベイズ更新から 50 桁で。
2. 定数 C = max_c c log2(1 + c^-2) と u*, c*。
3. 乱択と最適化で J / sqrt(k eps) > C の例を探す (見つからなければ PASS)。構成で C に近づくことも。
4. R の全域の値: 二値の sup R/sqrt(eps)、全出力数の sup R/sqrt(M eps) を最適化で探す。
"""
import math

import mpmath as mp
import numpy as np
from scipy.optimize import minimize

mp.mp.dps = 50


def RI_exact(prior, K):
    """prior: 仮説の確率の列、K: 仮説ごとの出力の確率の行。mpmath で R, I (ビット)。"""
    M = len(K[0])
    R = I = mp.mpf(0)
    for i in range(M):
        qi = sum(p * row[i] for p, row in zip(prior, K))
        if qi == 0:
            continue
        post = [p * row[i] / qi for p, row in zip(prior, K)]  # 観測 i の後の事後
        mi = sum(pp * row[i] for pp, row in zip(post, K))      # 同じ行動をもう一度した時に i を予測する確率
        R += qi * mp.log(mi / qi, 2)
        for p, row in zip(prior, K):
            if row[i] > 0:
                I += p * row[i] * mp.log(row[i] / qi, 2)
    return R, I


# 1. 二値の例
t = mp.mpf(2) ** -16
R, I = RI_exact([1 - t**2, t**2], [[1 - t, t], [mp.mpf(0), mp.mpf(1)]])
print("binary t=2^-16: R/t =", mp.nstr(R / t, 18), " I/t =", mp.nstr(I / t, 18), " J/t =", mp.nstr((R - I) / t, 18))
assert abs(R / t - mp.mpf("0.999993244608976443")) < mp.mpf(10) ** -17
assert abs((R - I) / t - mp.mpf("0.999749104151924833")) < mp.mpf(10) ** -17

# 2. 定数
f = lambda c: c * mp.log(1 + c**-2, 2)
cstar = mp.findroot(lambda c: mp.diff(f, c), 0.5)
ustar = 1 / cstar**2
C = f(cstar)
print("c* =", mp.nstr(cstar, 15), " u* =", mp.nstr(ustar, 16), " C =", mp.nstr(C, 20))
assert abs(C - mp.mpf("1.160997786789403869")) < mp.mpf(10) ** -17
assert abs(mp.log(1 + ustar) - 2 * ustar / (1 + ustar)) < mp.mpf(10) ** -30
Cf = float(C)


# 3. float の評価と探索
def RI(prior, K):
    """q_i <= 1e-150 の出力は外す (R にも I にも 1e-147 未満しか効かない。q^2 が float で 0 に潰れるのを避ける)。"""
    q = prior @ K
    m2 = prior @ (K**2)
    ok = q > 1e-150
    R = np.sum(q[ok] * np.log2((m2[ok] / q[ok]) / q[ok]))
    Ko, qo = K[:, ok], q[ok]
    with np.errstate(divide="ignore", invalid="ignore"):
        lr = np.where(Ko > 0, Ko * np.log2(np.where(Ko > 0, Ko, 1) / qo), 0.0)
    I = float(prior @ lr.sum(axis=1))
    return float(R), I


def softmax(z):
    z = z - z.max()
    e = np.exp(z)
    return e / e.sum()


def unpack(x, H, M):
    eps = 1 / (1 + math.exp(-min(max(x[0], -30.0), 30.0)))  # eps は 1e-13 より上 (float の桁落ちを避ける)
    w = softmax(x[1:H])  # 代替の仮説の中の重み (H-1 個)
    prior = np.concatenate([[1 - eps], eps * w])
    K = np.array([softmax(x[H + j * M: H + (j + 1) * M]) for j in range(H)])
    return eps, prior, K


def ratio_J(x, H, M):
    eps, prior, K = unpack(x, H, M)
    R, I = RI(prior, K)
    return (R - I) / math.sqrt((M - 1) * eps)


import sys

PARTS = sys.argv[1] if len(sys.argv) > 1 else "JR"           # J: 上界の探索、R: R の全域の値
J_MS = [int(z) for z in (sys.argv[2] if len(sys.argv) > 2 else "2,3,4,5").split(",")]
rng = np.random.default_rng(20261220 + sum(J_MS) + len(PARTS))
best = {}
for M in (J_MS if "J" in PARTS else []):
    for H in (2, 3, 4, M + 1):
        dim = H + H * M
        top = 0.0
        for trial in range(40):
            x0 = rng.normal(0, 3, dim)
            x0[0] = rng.uniform(-14, 2)
            r0 = ratio_J(x0, H, M)
            res = minimize(lambda x: -ratio_J(x, H, M), x0, method="Nelder-Mead",
                           options=dict(maxiter=4000, xatol=1e-9, fatol=1e-12))
            top = max(top, r0, -res.fun)
            assert top <= Cf + 1e-9, (M, H, top)
        best[(M, H)] = top
    print(f"M={M}: max J/sqrt(k eps) found = {max(v for (m, h), v in best.items() if m == M):.6f}  (C = {Cf:.6f})", flush=True)

# 構成 (第 3 節) で C に近づく事
for M in ((2, 4) if "J" in PARTS else ()):
    k = M - 1
    for eps in (1e-4, 1e-8, 1e-12):
        p = float(cstar) * math.sqrt(eps / k)
        K = np.zeros((M, M))
        K[0, 0] = 1 - k * p
        K[0, 1:] = p
        for j in range(1, M):
            K[j, j] = 1.0
        prior = np.concatenate([[1 - eps], np.full(k, eps / k)])
        R, I = RI(prior, K)
        print(f"construction M={M} eps={eps:g}: J/sqrt(k eps) = {(R - I) / math.sqrt(k * eps):.6f}")
if "J" in PARTS:
    print("PASS: no experiment exceeded J <= C sqrt((M-1) eps) for M in", J_MS)


# 4. R の全域の値
def ratio_R(x, H, M, norm):
    eps, prior, K = unpack(x, H, M)
    R, _ = RI(prior, K)
    return R / math.sqrt(norm * eps)


for M in ((2, 3, 4, 5, 6) if "R" in PARTS else ()):
    top = 0.0
    for H in (2, 3, M + 1):
        dim = H + H * M
        for trial in range(30):
            x0 = rng.normal(0, 3, dim)
            x0[0] = rng.uniform(-8, 3)
            res = minimize(lambda x: -ratio_R(x, H, M, M), x0, method="Nelder-Mead",
                           options=dict(maxiter=4000, xatol=1e-10, fatol=1e-13))
            top = max(top, -res.fun)
    extra = ""
    if M == 2:
        extra = f"   (x sqrt2 = sup R/sqrt(eps) = {top * math.sqrt(2):.6f})"
    print(f"M={M}: max R/sqrt(M eps) found = {top:.6f}{extra}", flush=True)
