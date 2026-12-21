# PH2_8278 反対尋問: Prop 4.2 の等号と Prop 4.1 の両側の集中を、前の台本に頼らずに確かめ直す。
# 攻撃は組み立てない。固定した行列 Q (付録 A.4 の「Q を固定」) と確率ベクトルの上の最小化だけ。
from fractions import Fraction as F
from itertools import product
import math
import random

import numpy as np


def bil(x, Q, y):
    """x^T Q y (分数でも浮動小数でも)"""
    return sum(x[a] * Q[a][b] * y[b] for a in range(len(x)) for b in range(len(y)))


def true_min(Q, pib, nub, eps, xi):
    """min over pi_a, nu_a in 単体 of pihat^T Q nu  ((7) の形)。双線形なので頂点で足りる。"""
    n, m = len(pib), len(nub)
    vals = []
    for i, j in product(range(n), range(m)):
        ph = [eps * (1 if k == i else 0) + (1 - eps) * pib[k] for k in range(n)]
        nu = [xi * (1 if k == j else 0) + (1 - xi) * nub[k] for k in range(m)]
        vals.append(bil(ph, Q, nu))
    return min(vals)


def norms(Q, pib, nub, q):
    A = np.array(Q, dtype=float)
    return {
        'entry_q': float(np.sum(np.abs(A) ** q) ** (1 / q)),
        'Qnub_q': float(np.sum(np.abs(A @ np.array(nub, float)) ** q) ** (1 / q)),
        'maxabs': float(np.max(np.abs(A))),
    }


print('=== 1. Q が行動によらず一定 (1 状態, r=1, gamma=9/10, V=10 なので Q = 1 + 9/10*10 = 10) ===')
c = F(1) + F(9, 10) * 10
for nA in (2, 3):
    Q = [[c] * nA for _ in range(nA)]
    pib = [F(1, nA)] * nA
    nub = [F(1, nA)] * nA
    for eps, xi in [(F(1), F(1, 10)), (F(0), F(1, 4)), (F(1, 2), F(1, 2))]:
        tm = true_min(Q, pib, nub, eps, xi)
        bb = bil(pib, Q, nub)
        for p in (2, 1.5):
            q = p / (p - 1)
            for k, nq in norms(Q, pib, nub, q).items():
                br = float(bb) - float(eps + xi + eps * xi) * nq
                print(f' |A|={nA} eps={eps} xi={xi} p={p} {k:8s}: 本当の min B = {tm}, B^pi_b = {bb}, 論文の B^R = {br:.4f}, 差 = {float(tm) - br:.4f}')

print()
print('=== 2. 一般の Q (2x2) と頂点の総当たり ===')
Q = [[F(3), F(1)], [F(0), F(2)]]
pib, nub, eps, xi = [F(1), F(0)], [F(1, 2), F(1, 2)], F(1, 2), F(1, 4)
tm = true_min(Q, pib, nub, eps, xi)
bb = bil(pib, Q, nub)
print(' 本当の min =', tm, ' B^pi_b =', bb)
for p in (2,):
    q = p / (p - 1)
    for k, nq in norms(Q, pib, nub, q).items():
        for s_name, s in (('as printed', 1.0), ('2^(1/p) kept', 2 ** (1 / p))):
            br = float(bb) - float(eps + xi + eps * xi) * s * nq
            print(f'  {k:8s} {s_name:13s} B^R = {br:.4f}')

print()
print('=== 3. 球に緩めた問題でも 3 つの最小を別々に取ると合わない (定数 Q, |A|=2, p=2) ===')
# x, y: ||x||_2 <= e, ||y||_2 <= x_i (和 0 の制約なし)。(x+pib)^T Q (y+nub) = c (1+sx)(1+sy), sx = 1^T x in [-e sqrt2, e sqrt2]
for e, x in [(1.0, 0.1), (0.3, 0.2)]:
    a, b = e * math.sqrt(2), x * math.sqrt(2)
    joint = min(10 * (1 + sx) * (1 + sy) for sx in (-a, a) for sy in (-b, b))
    sep = 10 - 10 * a - 10 * b - 10 * a * b  # 3 つの項を別々に最小化して足した値
    print(f'  eps={e} xi={x}: 合わせた最小 = {joint:.4f}, 別々の和 = {sep:.4f}')

print()
print('=== 4. 片側の不等式 B^R <= 本当の min は成り立つか (直し方の向きの確かめ, 成分の q ノルム, 2^(1/p) を残す) ===')
rng = random.Random(1)
bad = 0
for t in range(3000):
    n = rng.choice([2, 3, 4])
    Qf = [[rng.uniform(-5, 5) for _ in range(n)] for _ in range(n)]
    w = [rng.random() for _ in range(n)]; pib = [v / sum(w) for v in w]
    w = [rng.random() for _ in range(n)]; nub = [v / sum(w) for v in w]
    eps, xi = rng.random(), rng.random()
    p = rng.choice([1.5, 2.0, 3.0]); q = p / (p - 1)
    tm = true_min(Qf, pib, nub, eps, xi)
    nq = norms(Qf, pib, nub, q)['entry_q']
    s = 2 ** (1 / p)
    br = bil(pib, Qf, nub) - (s * eps + s * xi + s * s * eps * xi) * nq
    if br > tm + 1e-9:
        bad += 1
print(f'  3000 個のうち B^R > 本当の min になった数: {bad}')

print()
print('=== 5. Prop 4.1 後半 (両側の集中) ===')
# 決定的な pi_a = pi_b (いつも行動 0)。k 人が eps=1 なら xi = k/N だが nu = nu_b なので ||nu - nu_b||_p = 0。
for N, k in [(10, 2), (10, 10), (100, 20), (1000, 100)]:
    xi = k / N
    for p in (1, 2):
        delta = 2 ** (1 / p) * xi
        lhs = 1.0  # |0 - 2^(1/p) xi| >= delta は確率 1
        rhs = 2 * math.exp(-2 * N * delta ** 2 / 2 ** (2 / p))
        print(f'  N={N} k={k} p={p}: 左辺 = {lhs}, 右辺 = {rhs:.4g}, 崩れる = {lhs > rhs}')
