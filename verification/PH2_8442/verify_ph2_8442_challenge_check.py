# PH2_8442 の反対尋問: 前の台本は使わず、自分で書き直して確かめる。
# A. 印刷どおりの RoundCascade (辺 (i,j) も点の tau_i を使う) で、星の部品の Lemma 6 / Theorem 4。
# B. LP の整数性の差: Lemma 5 と Lemma 6 はどんな丸めでも同時には成り立たない事。
# C. 自然な直し (辺ごとに独立な tau_ij) でも Theorem 4 が戻らない事 (おとりの星の例)。
import itertools
import math

import numpy as np
from scipy.optimize import linprog

rng = np.random.default_rng(12345)


def solve_lp(V0, edges, pools, a, b, c, d):
    """論文 p.4-5 の LP 緩和 (x,y>=0、z は z>=x)。V0: 種の候補、edges: (i,j)、pools: 正のプールの点の集合。
    返り値: x[i], y[(i,j)], LP 値 (定数 sum b を含む)。"""
    nV, nE = len(V0), len(edges)
    idx = {v: t for t, v in enumerate(V0)}
    nv = nV + 2 * nE  # x, y, z
    cost = np.zeros(nv)
    for v in V0:
        cost[idx[v]] = a[v] - b[v]
    A, ub = [], []
    for e, (i, j) in enumerate(edges):
        cost[nV + e] = c[(i, j)]
        cost[nV + nE + e] = d[(i, j)]
        r = np.zeros(nv); r[nV + e] = 1; r[idx[i]] = -1; A.append(r); ub.append(0)       # x_i - y_ij >= 0
        r = np.zeros(nv); r[idx[i]] = 1; r[nV + nE + e] = -1; A.append(r); ub.append(0)  # z_ij >= x_i
    for g in pools:
        r = np.zeros(nv)
        for e, (i, j) in enumerate(edges):
            if j in g:
                r[nV + e] = -1
        A.append(r); ub.append(-1)  # sum_{j in g} sum_i y_ij >= 1
    res = linprog(cost, A_ub=np.array(A), b_ub=np.array(ub), bounds=[(0, None)] * nv, method="highs")
    assert res.status == 0
    x = {v: res.x[idx[v]] for v in V0}
    y = {edges[e]: res.x[nV + e] for e in range(nE)}
    return x, y, res.fun + sum(b[v] for v in V0)


def cost1(seeds, live, V0, edges, a, b, c, d):
    """式 (2) の Cost1。V1 の点は種にならないので b は V0 の点だけ数える (整数計画の目的と同じ)。"""
    s = sum(a[v] if v in seeds else b[v] for v in V0)
    for e in edges:
        if e[0] in seeds:
            s += c[e] if e in live else d[e]
    return s


def brute_opt(V0, edges, pools, a, b, c, d):
    """真の OPT: 種の集合 S ごとに、各プールへ 1 本だけ生きた辺を置く (c>=d なので余分は生かさない)。"""
    best = math.inf
    for r in range(1, len(V0) + 1):
        for S in itertools.combinations(V0, r):
            S = set(S)
            out = [e for e in edges if e[0] in S]
            ok = all(any(e[1] in g for e in out) for g in pools)
            if not ok:
                continue
            # プールごとに c-d の一番小さい辺を生かす (この例は全部同じ確率なので一様)
            live = set()
            for g in pools:
                cand = [e for e in out if e[1] in g]
                live.add(min(cand, key=lambda e: c[e] - d[e]))
            best = min(best, cost1(S, live, V0, edges, a, b, c, d))
    return best


def round_printed(x, y, V0, edges):
    """Algorithm 2 (p.5) を印刷どおりに: tau_i は点ごと、辺 (i,j) は alpha*y_ij > tau_i で生きる。"""
    tau = {v: rng.random() for v in V0}
    X = {v: alpha * x[v] > tau[v] for v in V0}
    live = set()
    for e in edges:
        if alpha * y[e] > tau[e[0]]:
            live.add(e); X[e[0]] = True
    return {v for v in V0 if X[v]}, live


def round_peredge(x, y, V0, edges):
    """自然な直しの読み: 辺ごとに独立な tau_ij。"""
    X = {v: alpha * x[v] > rng.random() for v in V0}
    live = set()
    for e in edges:
        if alpha * y[e] > rng.random():
            live.add(e); X[e[0]] = True
    return {v for v in V0 if X[v]}, live


def feasible(seeds, live, pools):
    return all(any(e[1] in g for e in live) for g in pools)


# ---------------- A. 星の部品 (印刷どおりの丸め) ----------------
p0, pe = 1e-3, 0.1
A_, B_ = -math.log(p0), -math.log(1 - p0)
C_, D_ = -math.log(pe), -math.log(1 - pe)
print(f"A. p0={p0} pe={pe}: a={A_:.4f} b={B_:.6f} c={C_:.4f} d={D_:.4f} (仮定 1 c>=d: {C_ >= D_})")
for k, m in [(1, 3), (1, 10), (3, 10), (5, 10)]:
    alpha = 1 + math.log(k)
    V0 = [f"i{t}" for t in range(k)]
    edges = [(f"i{t}", f"j{t}_{l}") for t in range(k) for l in range(m)]
    pools = [{f"j{t}_{l}" for l in range(m)} for t in range(k)]
    a = {v: A_ for v in V0}; b = {v: B_ for v in V0}
    c = {e: C_ for e in edges}; d = {e: D_ for e in edges}
    x, y, lpval = solve_lp(V0, edges, pools, a, b, c, d)
    xs = sorted(set(round(v, 9) for v in x.values())); ys = sorted(set(round(v, 9) for v in y.values()))
    p_inf_exact = 1 - min(1, alpha / m) ** k
    N = 20000 if k <= 3 else 200000
    nf = 0; costs = []
    for _ in range(N):
        S, L = round_printed(x, y, V0, edges)
        if feasible(S, L, pools):
            nf += 1; costs.append(cost1(S, L, V0, edges, a, b, c, d))
    opt = brute_opt(V0, edges, pools, a, b, c, d) if k <= 3 else k * (A_ + C_ + (m - 1) * D_)
    line = f"  k={k} m={m} alpha={alpha:.3f}: LP x*={xs} y*={ys} LP値={lpval:.4f} OPT={opt:.4f}"
    line += f" | Pr[不成立] 正確={p_inf_exact:.4f} 模擬={1 - nf / N:.4f} 上界 k e^-alpha={k * math.exp(-alpha):.4f}"
    if costs:
        line += f" | 成立時の費用={np.mean(costs):.4f} 比={np.mean(costs) / opt:.3f} vs 2+2lnk={2 + 2 * math.log(k):.3f}"
    print(line)

print("  k e^{-alpha} は alpha=1+ln k なら常に 1/e:", [round(k * math.exp(-(1 + math.log(k))), 6) for k in (1, 7, 100)])

# ---------------- B. 整数性の差 (どの丸めでも Lemma 5 と 6 は両立しない) ----------------
print("B. k=1 の星、m を変える: Lemma 6 が成り立つ (成立 >= 1-1/e) 丸めなら E[Lemma 5 の左辺] >= (1-1/e)(OPT - b)")
for m in (3, 10, 100, 1000):
    alpha = 1.0
    lp = B_ + (A_ - B_) / m + C_ + D_
    opt = A_ + C_ + (m - 1) * D_
    lower = (1 - 1 / math.e) * (opt - B_)
    print(f"  m={m}: OPT*={lp:.4f} OPT={opt:.4f} 比={opt / lp:.2f}  下限 {lower:.4f} > alpha*OPT*={alpha * lp:.4f}: {lower > alpha * lp}")

# ---------------- C. 自然な直し tau_ij でも崩れる (おとりの星) ----------------
print("C. おとりの星: 特別な種 s が各プールに 1 本ずつ、おとり i_t がプール t に m 本 (m > k)")
p0, pe = 1e-6, 0.4
A_, B_ = -math.log(p0), -math.log(1 - p0)
C_, D_ = -math.log(pe), -math.log(1 - pe)
for k, m in [(8, 9), (12, 13)]:
    alpha = 1 + math.log(k)
    V0 = ["s"] + [f"i{t}" for t in range(k)]
    edges = [("s", f"u{t}") for t in range(k)] + [(f"i{t}", f"w{t}_{l}") for t in range(k) for l in range(m)]
    pools = [{f"u{t}"} | {f"w{t}_{l}" for l in range(m)} for t in range(k)]
    a = {v: A_ for v in V0}; b = {v: B_ for v in V0}
    c = {e: C_ for e in edges}; d = {e: D_ for e in edges}
    x, y, lpval = solve_lp(V0, edges, pools, a, b, c, d)
    opt = brute_opt(V0, edges, pools, a, b, c, d) if k <= 8 else A_ + k * C_ + k * B_
    N = 20000
    nf = 0; costs = []; allc = []
    for _ in range(N):
        S, L = round_peredge(x, y, V0, edges)
        cst = cost1(S, L, V0, edges, a, b, c, d)
        allc.append(cst)
        if feasible(S, L, pools):
            nf += 1; costs.append(cst)
    print(f"  k={k} m={m} alpha={alpha:.3f}: x*_s={x['s']:.4f} x*_i={x['i0']:.4f} LP値={lpval:.4f} OPT={opt:.4f} (式 a+kc+kb={A_ + k * C_ + k * B_:.4f})")
    print(f"     tau_ij の丸め: 成立 {nf / N:.4f}, 成立時の費用 {np.mean(costs):.3f} 比 {np.mean(costs) / opt:.3f},"
          f" E[費用] 比 {np.mean(allc) / opt:.3f}  vs 2+2lnk={2 + 2 * math.log(k):.3f}")
    # 同じ例で印刷どおりの丸め
    nf = 0; costs = []
    for _ in range(N):
        S, L = round_printed(x, y, V0, edges)
        if feasible(S, L, pools):
            nf += 1; costs.append(cost1(S, L, V0, edges, a, b, c, d))
    print(f"     印刷どおりの丸め: 成立 {nf / N:.4f} (正確 (alpha/m)^k={(alpha / m) ** k:.4f})"
          + (f", 成立時の比 {np.mean(costs) / opt:.3f}" if costs else ""))
