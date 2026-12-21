# PH2_8442 Lemma 6 / Theorem 4 (RoundCascade) と Lemma 1 (p_e=1/2 の端) を小さい例で確かめる。
# 例: k 個の離れた部品。部品 g は V0 の 1 点 i_g と V1 の m 点 j_1..j_m、辺 (i_g, j_l)。正のプール g={j_1..j_m}。
import math
import itertools
import numpy as np
from scipy.optimize import linprog

rng = np.random.default_rng(0)


def build_lp(k, m, a, b, c, d):
    # 変数: 部品ごとに x_i, y_i1..y_im, z_i1..z_im
    nv = k * (1 + 2 * m)
    cost = np.zeros(nv)
    A, ub = [], []
    for g in range(k):
        base = g * (1 + 2 * m)
        cost[base] = a - b  # a x + b(1-x) = b + (a-b) x
        for l in range(m):
            cost[base + 1 + l] = c
            cost[base + 1 + m + l] = d
            row = np.zeros(nv); row[base + 1 + l] = 1; row[base] = -1; A.append(row); ub.append(0)  # y <= x
            row = np.zeros(nv); row[base] = 1; row[base + 1 + m + l] = -1; A.append(row); ub.append(0)  # x <= z
        row = np.zeros(nv); row[base + 1:base + 1 + m] = -1; A.append(row); ub.append(-1)  # sum_j y >= 1
    res = linprog(cost, A_ub=np.array(A), b_ub=np.array(ub), bounds=[(0, None)] * nv, method="highs")
    return res, cost


def round_cascade(x, k, m, alpha):
    # 論文の Algorithm 2 そのまま: 点 i ごとに tau_i、辺 (i,j) も同じ tau_i で判定
    feasible = True
    X = np.zeros(k); Y = np.zeros((k, m))
    for g in range(k):
        base = g * (1 + 2 * m)
        tau = rng.random()
        X[g] = 1.0 if alpha * x[base] > tau else 0.0
        for l in range(m):
            if alpha * x[base + 1 + l] > tau:
                Y[g, l] = 1; X[g] = 1
        if Y[g].sum() == 0:
            feasible = False
    return feasible, X, Y


p0, pe = 1e-3, 0.1  # 種の確率は小さく、辺の感染確率は 1/2 以下 (仮定 1)
a, b = -math.log(p0), -math.log(1 - p0)
c, d = -math.log(pe), -math.log(1 - pe)
print(f"a={a:.4f} b={b:.6f} c={c:.4f} d={d:.4f}  (c>=d: {c >= d})")
for k, m in [(1, 3), (1, 10), (5, 10), (50, 10)]:
    alpha = 1 + math.log(k)
    res, cost = build_lp(k, m, a, b, c, d)
    x = res.x
    xs = x[0]; ys = x[1:1 + m]
    exact_cov = min(1.0, alpha * ys.max())  # 部品が覆われる確率 (同じ tau)
    p_inf = 1 - exact_cov ** k
    sims = [round_cascade(x, k, m, alpha)[0] for _ in range(20000)]
    print(f"k={k} m={m} alpha={alpha:.3f}: LP の x*={xs:.4f} y*={np.round(ys, 4)}  LP 値 (b を除く)={res.fun:.4f}")
    print(f"   Pr[不成立] 正確={p_inf:.4f}  模擬={1 - np.mean(sims):.4f}   Lemma 6 の上界 k e^-alpha={k * math.exp(-alpha):.4f}")

print("=== k=1, m=10: 成立した時の出力の費用と OPT (Cost1, b の項は全部の解で同じなので除く) ===")
k, m = 1, 10
# 成立した出力: tau < alpha*y* -> X=1, 全部の Y=1 (同じ tau)、Z=0
cost_out = a + m * c
# OPT: 種を 1 つ、1 本の辺で感染、残り m-1 本は d (総当たりで確かめる)
best = None
for seed in [0, 1]:
    for live in itertools.product([0, 1], repeat=m):
        if seed == 0 and sum(live) > 0:
            continue
        if sum(live) == 0:
            continue  # プールを覆わない
        cst = (a if seed else b) + c * sum(live) + d * (m - sum(live))
        best = cst if best is None else min(best, cst)
print(f"成立した時の費用={cost_out:.4f}  OPT={best:.4f}  比={cost_out / best:.3f}  主張の比 2+2ln k={2 + 2 * math.log(k):.3f}")

print("=== Lemma 1 の端 p_e=1/2: 三角形 r-a-b、正のプール {a},{b} ===")
cc = dd = math.log(2)
edges = [("r", "a"), ("a", "b"), ("r", "b")]
def cost_T(ET):
    VT = {"r", "a", "b"}
    s = 0
    for e in edges:
        if e in ET:
            s += cc
        elif e[0] in VT and e[1] in VT:
            s += dd  # lambda
    return s
for ET in [[("r", "a"), ("a", "b")], [("r", "a"), ("r", "b")], edges]:
    print(ET, f"{cost_T(ET):.4f}")
