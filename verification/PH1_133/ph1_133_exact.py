"""PH1_133 の反例の例 (3 人の経路探索) で、4 つの問題の厳密な最適値 (費用の和) を、
別々の 2 つのやり方 (3 人の同時状態の A* と ICTS) で計算し、それぞれ最適な計画を 1 つ出す。

例 (4 近傍の格子の部分グラフ、62 頂点):
  y=0 の列 (x=-6..18) と y=-5 の列 (x=-6..18) を、(-6,y) と (18,y) (y=-4..-1) でつないだ大きな輪に、
  b=(0,0) から (0,1)・(0,2)、e=(7,0) から (7,1)・(7,2) の枝が付く。廊下は b〜e (内部 (1,0)〜(6,0)、k=7)。
  a1: (-6,0) → (7,2) (左の組)、a2: (8,0) → (0,2)、a3: (18,0) → (0,1) (右の組)。
決まり: 標準の MAPF。頂点の衝突と入れ替わり (同じ辺を同じ 1 歩で逆向きに通る) を禁止し、着いた者はゴールに留まる。
  1 人の費用は「その時刻から後ずっとゴールに居る」最初の時刻で、費用の和を最小にする。
問題: ROOT (制約なし)、LEFT と RIGHT (AAAI-26 の会議録 p.29621 の式で作る、根の 2 つの子の範囲の制約)、
  LEFT_MIN (左の式の max_j を min_j にした変形)。
使い方: python ph1_133_exact.py [--json]   (2 つのやり方の最適値が 1 つでも違えば終了コード 1)
"""
import heapq
import itertools
import json
import sys
import time
from collections import deque

CELLS = sorted({(x, 0) for x in range(-6, 19)} | {(x, -5) for x in range(-6, 19)}
               | {(x, y) for x in (-6, 18) for y in range(-4, 0)} | {(0, 1), (0, 2), (7, 1), (7, 2)})
IDX = {c: i for i, c in enumerate(CELLS)}
NB = [[IDX[d] for d in ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)) if d in IDX] for x, y in CELLS]
STEP = [[v] + NB[v] for v in range(len(CELLS))]  # 1 歩で行ける所 (待つ・隣)
B, E = IDX[(0, 0)], IDX[(7, 0)]
INTERIOR = frozenset(IDX[(x, 0)] for x in range(1, 7))
K = len(INTERIOR) + 1
NAMES = ("a1", "a2", "a3")
N = len(NAMES)
START = (IDX[(-6, 0)], IDX[(8, 0)], IDX[(18, 0)])
GOAL = (IDX[(7, 2)], IDX[(0, 2)], IDX[(0, 1)])
LEFT_GROUP, RIGHT_GROUP = (0,), (1, 2)
INF = float("inf")


def bfs(source, banned=frozenset()):
    """source からの最短の歩数 (banned の頂点は通らない)。"""
    dist = {source: 0}
    queue = deque([source])
    while queue:
        v = queue.popleft()
        for u in NB[v]:
            if u not in dist and u not in banned:
                dist[u] = dist[v] + 1
                queue.append(u)
    return dist


FROM_START = [bfs(s) for s in START]        # t_i(v)
DETOUR = [bfs(s, INTERIOR) for s in START]  # t'_i(v): 廊下の内部を通らない道
TO_GOAL = [bfs(g) for g in GOAL]


def problems():
    """4 つの問題の制約。制約 (者, 頂点, lo, hi) は「時刻 lo..hi に、その者はその頂点に居ない」。"""
    def left_end(i, agg):  # 左の者 i の e の範囲の上端: agg_j min(t'_i(e) - 1, t_j(b) + k)
        return agg(min(DETOUR[i][E] - 1, FROM_START[j][B] + K) for j in RIGHT_GROUP)

    def right_end(j):  # 右の者 j の b の範囲の上端: max_i min(t'_j(b) - 1, t_i(e) + k)
        return max(min(DETOUR[j][B] - 1, FROM_START[i][E] + K) for i in LEFT_GROUP)

    return {"ROOT": [],
            "LEFT": [(i, E, 0, left_end(i, max)) for i in LEFT_GROUP],
            "RIGHT": [(j, B, 0, right_end(j)) for j in RIGHT_GROUP],
            "LEFT_MIN": [(i, E, 0, left_end(i, min)) for i in LEFT_GROUP]}


def forbidden(cons):
    """者ごとの、居てはいけない (頂点, 時刻) の集合。"""
    out = [set() for _ in range(N)]
    for i, v, lo, hi in cons:
        out[i].update((v, t) for t in range(lo, hi + 1))
    return out


def cost_of(path, goal):
    """その時刻から後ずっとゴールに居る最初の時刻 (path の後はゴールに留まる)。"""
    c = len(path) - 1
    while c > 0 and path[c - 1] == goal:
        c -= 1
    return c


def check_plan(paths, cons):
    """計画を確かめる (探索とは別の数え方)。動き・衝突・制約を見て、費用の和を返す。"""
    forb = forbidden(cons)
    at = lambda i, t: paths[i][min(t, len(paths[i]) - 1)]
    for i in range(N):
        p = paths[i]
        assert p[0] == START[i] and p[-1] == GOAL[i], f"{NAMES[i]} の出発かゴールが違う"
        assert all(p[t + 1] in STEP[p[t]] for t in range(len(p) - 1)), f"{NAMES[i]} が隣でない所へ動く"
        # 探索は一度ゴールに着いてから離れる道も許すが、出した計画はどれも最初に着いたら離れない。
        # = 「最初にゴールに着いたら止まる」という厳しい読み方でも、同じ最適値になる
        assert all(v == GOAL[i] for v in p[p.index(GOAL[i]):]), f"{NAMES[i]} が最初にゴールに着いた後に離れる"
    horizon = max(len(p) for p in paths) + max((hi for *_, hi in cons), default=0) + 1
    for t in range(horizon):
        for i in range(N):
            assert (at(i, t), t) not in forb[i], f"{NAMES[i]} が時刻 {t} に制約を破る"
            for j in range(i + 1, N):
                assert at(i, t) != at(j, t), f"{NAMES[i]} と {NAMES[j]} が時刻 {t} に頂点で衝突"
                assert not (at(i, t) == at(j, t + 1) and at(i, t + 1) == at(j, t) and at(i, t) != at(i, t + 1)), \
                    f"{NAMES[i]} と {NAMES[j]} が時刻 {t} で入れ替わる"
    return sum(cost_of(paths[i], GOAL[i]) for i in range(N))


# ---- やり方 A: 3 人の同時状態の A* ----

def remaining_table(i, forb, horizon):
    """者 i が (頂点, 時刻) からゴールに着いて留まれるまでの最少の歩数 (ほかの者は無視、自分の制約は守る)。
    時刻は horizon で頭打ち (horizon からは制約が無いので、ただの距離)。A* の下限に使う (許容的で一貫)。"""
    table = [None] * (horizon + 1)
    table[horizon] = [TO_GOAL[i][v] for v in range(len(CELLS))]
    for t in range(horizon - 1, -1, -1):
        can_stay = all((GOAL[i], u) not in forb for u in range(t, horizon))
        table[t] = [INF if (v, t) in forb else 0 if v == GOAL[i] and can_stay
                    else 1 + min((table[t + 1][u] for u in STEP[v] if (u, t + 1) not in forb), default=INF)
                    for v in range(len(CELLS))]
    return table


def solve_joint(cons):
    """状態は (3 者の位置, 終わった者の印, 時刻)。終わった者はゴールに留まって動かない。
    1 歩の費用は、その歩の前にまだ終わっていない者の数 (者の費用 = 終わった時刻、の和になる)。"""
    began = time.perf_counter()
    horizon = max((hi for *_, hi in cons), default=-1) + 1
    forb = forbidden(cons)
    rem = [remaining_table(i, forb[i], horizon) for i in range(N)]
    full = (1 << N) - 1

    def h(pos, done, t):
        return sum(rem[i][t][pos[i]] for i in range(N) if not done >> i & 1)

    def finishes(pos, done, t):
        """時刻 t に、ゴールに居るまだの者のうち、ここで終わる者の選び方を全部 (誰も終わらない形も含む)。"""
        ready = [i for i in range(N) if not done >> i & 1 and pos[i] == GOAL[i]
                 and all((GOAL[i], u) not in forb[i] for u in range(t, horizon))]
        for r in range(len(ready) + 1):
            for chosen in itertools.combinations(ready, r):
                yield done | sum(1 << i for i in chosen)

    assert all((START[i], 0) not in forb[i] for i in range(N))
    heap, best, parent, tick = [], {}, {}, itertools.count()
    for done in finishes(START, 0, 0):
        state = (START, done, 0)
        best[state], parent[state] = 0, None
        heapq.heappush(heap, (h(START, done, 0), 0, next(tick), state))
    expanded = 0
    while heap:
        _, g, _, state = heapq.heappop(heap)
        if g > best[state]:
            continue
        pos, done, t = state
        if done == full:
            chain = []
            while state is not None:
                chain.append(state)
                state = parent[state]
            chain.reverse()
            ends = [next(k for k, s in enumerate(chain) if s[1] >> i & 1) for i in range(N)]
            paths = [[chain[k][0][i] for k in range(ends[i] + 1)] for i in range(N)]
            assert sum(ends) == g
            return {"opt": g, "expanded": expanded, "seconds": time.perf_counter() - began, "paths": paths}
        expanded += 1
        nt = min(t + 1, horizon)  # 頭打ちの次の時刻 (t < horizon の間は本当の時刻)
        step_cost = N - bin(done).count("1")
        options = [(pos[i],) if done >> i & 1 else STEP[pos[i]] for i in range(N)]
        for new in itertools.product(*options):
            if new[0] == new[1] or new[0] == new[2] or new[1] == new[2]:
                continue  # 頂点の衝突
            if any(new[i] == pos[j] and new[j] == pos[i] and new[i] != pos[i] for i, j in ((0, 1), (0, 2), (1, 2))):
                continue  # 入れ替わり
            if t < horizon and any((new[i], t + 1) in forb[i] for i in range(N)):
                continue
            ng = g + step_cost
            for ndone in finishes(new, done, nt):
                nstate = (new, ndone, nt)
                if ng < best.get(nstate, INF):
                    best[nstate], parent[nstate] = ng, state
                    heapq.heappush(heap, (ng + h(new, ndone, nt), ng, next(tick), nstate))
    raise RuntimeError("解が無い")


# ---- やり方 B: ICTS (各人の到着期限の組を和の小さい順に試す) ----
# 2 つ目の確かめ方には ICTS を使う (CBS も試したが、待つ場所と時刻の同じ費用の選び方で分かれ続け、右の子でも 2 分で終わらなかった)。

def layers(i, cost, forb, horizon):
    """者 i が時刻 cost までにゴールに着き、その後も留まる道 (早く着いて待つ道も含む) の、時刻ごとに通りうる頂点の集合 (MDD)。
    無ければ None。"""
    if (START[i], 0) in forb or any((GOAL[i], t) in forb for t in range(cost, horizon)):
        return None
    reach = [{START[i]}]
    for t in range(1, cost + 1):
        reach.append({u for v in reach[-1] for u in STEP[v] if (u, t) not in forb})
    if GOAL[i] not in reach[cost]:
        return None
    out = [None] * (cost + 1)
    out[cost] = {GOAL[i]}
    for t in range(cost - 1, -1, -1):
        out[t] = {v for v in reach[t] if any(u in out[t + 1] for u in STEP[v])}
    return out


def joint_paths(mdds, costs):
    """3 人が自分の MDD の道を同時に、衝突なしで通れるか (時刻つきの深さ優先)。通れれば道を返す。"""
    end = max(costs)
    nexts = lambda i, t, v: (v,) if t >= costs[i] else [u for u in STEP[v] if u in mdds[i][t + 1]]
    root = (0, START)
    parent, stack, visited = {root: None}, [root], 0
    while stack:
        t, pos = node = stack.pop()
        visited += 1
        if t == end:
            chain = []
            while node is not None:
                chain.append(node[1])
                node = parent[node]
            chain.reverse()
            return [[chain[k][i] for k in range(costs[i] + 1)] for i in range(N)], visited
        for new in itertools.product(*(nexts(i, t, pos[i]) for i in range(N))):
            if new[0] == new[1] or new[0] == new[2] or new[1] == new[2]:
                continue
            if any(new[i] == pos[j] and new[j] == pos[i] and new[i] != pos[i] for i, j in ((0, 1), (0, 2), (1, 2))):
                continue
            if (t + 1, new) not in parent:
                parent[(t + 1, new)] = node
                stack.append((t + 1, new))
    return None, visited


def solve_icts(cons):
    """1 人ずつの最少の費用から始め、到着期限の組 (c1, c2, c3) を和の小さい順に試す。
    各 MDD は期限以下の費用の道を含むが、最初に通れた期限の和は本当の最適費用に等しい (それより小さい和は先に試している)。"""
    began = time.perf_counter()
    horizon = max((hi for *_, hi in cons), default=-1) + 1
    forb = forbidden(cons)
    cache = {}

    def mdd(i, c):
        if (i, c) not in cache:
            cache[(i, c)] = layers(i, c, forb[i], horizon)
        return cache[(i, c)]

    base = [next(c for c in itertools.count() if mdd(i, c) is not None) for i in range(N)]
    vectors = states = 0
    for extra in itertools.count():
        for d0 in range(extra + 1):
            for d1 in range(extra - d0 + 1):
                costs = (base[0] + d0, base[1] + d1, base[2] + extra - d0 - d1)
                mdds = [mdd(i, costs[i]) for i in range(N)]
                if any(m is None for m in mdds):
                    continue
                vectors += 1
                paths, visited = joint_paths(mdds, costs)
                states += visited
                if paths:
                    return {"opt": sum(costs), "vectors": vectors, "joint_states": states,
                            "seconds": time.perf_counter() - began, "paths": paths}


def main():
    as_json = "--json" in sys.argv[1:]
    out = {"instance": {"num_vertices": len(CELLS), "k": K, "b": list(CELLS[B]), "e": list(CELLS[E]),
                        "agents": {NAMES[i]: {"start": list(CELLS[START[i]]), "goal": list(CELLS[GOAL[i]])} for i in range(N)}},
           "times": {"t1_e": FROM_START[0][E], "t2_b": FROM_START[1][B], "t3_b": FROM_START[2][B],
                     "t1_e_detour": DETOUR[0][E], "t2_b_detour": DETOUR[1][B], "t3_b_detour": DETOUR[2][B]},
           "problems": {}}
    lines, differ, opt = [], [], {}
    for name, cons in problems().items():
        a, b = solve_joint(cons), solve_icts(cons)
        entry = {"constraints": [{"agent": NAMES[i], "vertex": list(CELLS[v]), "lo": lo, "hi": hi} for i, v, lo, hi in cons]}
        for key, r, counts in (("astar", a, ("expanded",)), ("icts", b, ("vectors", "joint_states"))):
            assert check_plan(r["paths"], cons) == r["opt"], f"{name}/{key}: 計画の費用が最適値と合わない"
            entry[key] = {"opt": r["opt"], **{c: r[c] for c in counts}, "seconds": round(r["seconds"], 3),
                          "plan": {NAMES[i]: [list(CELLS[v]) for v in r["paths"][i]] for i in range(N)},
                          "costs": {NAMES[i]: cost_of(r["paths"][i], GOAL[i]) for i in range(N)}}
        out["problems"][name] = entry
        opt[name] = a["opt"]
        if a["opt"] != b["opt"]:
            differ.append(name)
        rng = "、".join(f"{NAMES[i]} は {CELLS[v]} に時刻 {lo}..{hi} で居ない" for i, v, lo, hi in cons) or "制約なし"
        lines.append(f"{name} ({rng}): 最適 {a['opt']} (内訳 " + "・".join(f"{k} {c}" for k, c in entry["astar"]["costs"].items())
                     + f")。A* {a['opt']} (状態 {a['expanded']:,}・{a['seconds']:.1f} 秒)、"
                     f"ICTS {b['opt']} (費用の組 {b['vectors']:,}・同時の状態 {b['joint_states']:,}・{b['seconds']:.1f} 秒)")
    if as_json:
        print(json.dumps(out, ensure_ascii=False))
    else:
        print("\n".join(lines))
        print(f"根の最適 {opt['ROOT']} に対し、論文の式で分けた子の最適は LEFT {opt['LEFT']}・RIGHT {opt['RIGHT']}"
              f" (分けた後の最良 {min(opt['LEFT'], opt['RIGHT'])})。max を min にした左の子は {opt['LEFT_MIN']}。")
    if differ:
        print("2 つのやり方の最適値が違う: " + ", ".join(differ), file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
