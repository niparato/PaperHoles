"""PH2_6855 (IJCAI 2026「Beyond the Common Ranking Property」) Theorem 2 の反例を確かめる。

Theorem 2 は「弱いトップ連合の性質 (HGWTCP) を満たすどの快楽ゲームにも、強い個人安定 (SIS) な分割がある」。
定義は論文の §2 のとおり。IS: 1 人 i が今の連合から π の別の連合 C (か単独) へ移って得をし、C の誰も損をしないなら崩れる。
SIS: 人の組 S が動き (S の外の人どうしの同じ・別の連合の関係は保つ)、S の全員が得をし、移り先の連合の人が誰も損をしないなら崩れる。
トップ連合: V の中で、その連合 S の全員にとって V の中の最良の連合。弱いトップ連合: S を層 S1, S2, … に分け、
層 k の人にとって S より良い V の中の連合は、どれも前の層の人を含む。HGTCP・HGWTCP は空でないどの V にもそれがある事。

1. 記録の 4 人の例 (1: 124 > 13 > 1、2: 23 > 124 > 24 > 2、3: 13 > 23 > 3、4: 4 ~ 24 ~ 124、書いていない連合は単独より下で横並び)
   で HGTCP と HGWTCP が成り立ち、15 の分割のどれも IS でも SIS でもない。IS の移動 (1 人の移動) のつながりを調べ、
   どこから始めてどう動いても同じ 5 つの分割の輪に入る事と、輪に入るまでの最も長い移動の数を出す。
2. 1〜3 人のすべての弱順序の選好 (3 人では 1 人あたり 75 通りで 421,875 通り) で、HGWTCP を満たすのに SIS の分割が無い物の数。
使い方: python verify_ph2_6855.py
"""
import itertools
import time


def weak_orders(items):
    """items の弱順序を全部。各要素の順位 (0 が最良、同じ値は横並び) の辞書で返す。"""
    items = list(items)
    for ranks in itertools.product(range(len(items)), repeat=len(items)):
        used = sorted(set(ranks))
        if used == list(range(len(used))):  # 順位が 0 から詰まっている物だけ (重複なし)
            yield dict(zip(items, ranks))


def partitions(agents):
    """人の集合の分割を全部 (各連合は人のビットの集まり)。"""
    agents = list(agents)
    if not agents:
        yield []
        return
    first, rest = agents[0], agents[1:]
    for part in partitions(rest):
        yield [(1 << first)] + part
        for k in range(len(part)):
            yield part[:k] + [part[k] | (1 << first)] + part[k + 1:]


def members(mask):
    return [i for i in range(mask.bit_length()) if mask >> i & 1]


def owner(part):
    """人 → その人の連合。"""
    return {i: c for c in part for i in members(c)}


def is_moves(n, pref, part):
    """IS の移動 (1 人が得をし、移り先の誰も損をしない) でできる分割を全部。"""
    own = owner(part)
    out = []
    for i in range(n):
        here = own[i]
        for target in [c for c in part if c != here] + [0]:
            new = target | (1 << i)
            if new == here:
                continue
            if pref[i][new] < pref[i][here] and all(pref[j][new] <= pref[j][target] for j in members(target)):
                rest = [c for c in part if c not in (here, target)]
                left = here & ~(1 << i)
                out.append(sorted(rest + ([left] if left else []) + [new]))
    return out


def reachable(n, part, new, movers):
    """movers の外の人どうしの「同じ連合か」が part と new で変わらないか。"""
    a, b = owner(part), owner(new)
    stay = [i for i in range(n) if not movers >> i & 1]
    return all((a[i] == a[j]) == (b[i] == b[j]) for i in stay for j in stay)


def sis_blocks(n, parts):
    """(分割, 動く組 S, 動いた後の分割) のうち、到達の関係にある物を全部 (選好に依らない)。"""
    table = {}
    for part in parts:
        key = tuple(sorted(part))
        table[key] = []
        own = owner(part)
        for new in parts:
            nown = owner(new)
            for movers in range(1, 1 << n):
                if reachable(n, part, new, movers) and any(nown[i] != own[i] for i in members(movers)):
                    receivers = set()
                    for i in members(movers):
                        receivers.update(j for j in members(nown[i]) if not movers >> j & 1)
                    table[key].append((own, nown, members(movers), sorted(receivers)))
    return table


def is_sis(pref, blocks):
    """どの組 S の移動でも崩れなければ SIS。"""
    for own, nown, movers, receivers in blocks:
        if all(pref[i][nown[i]] < pref[i][own[i]] for i in movers) and \
                all(pref[j][nown[j]] <= pref[j][own[j]] for j in receivers):
            return False
    return True


def weak_top_exists(n, pref, V):
    """V に弱いトップ連合があるか。層は貪欲に作る (前の層が増えるほど条件は弱くなるので、貪欲で十分)。"""
    for S in range(1, 1 << n):
        if S & ~V:
            continue
        layered, left = 0, S
        while left:
            layer = 0
            for i in members(left):
                better = [T for T in range(1, 1 << n) if T >> i & 1 and not T & ~V and pref[i][T] < pref[i][S]]
                if all(T & layered for T in better):
                    layer |= 1 << i
            if not layer:
                break
            layered |= layer
            left &= ~layer
        if not left:
            return True
    return False


def top_exists(n, pref, V):
    """V にトップ連合 (全員にとって V の中の最良) があるか。"""
    for S in range(1, 1 << n):
        if S & ~V:
            continue
        if all(pref[i][S] <= pref[i][T] for i in members(S) for T in range(1, 1 << n) if T >> i & 1 and not T & ~V):
            return True
    return False


def holds(n, pref, test):
    return all(test(n, pref, V) for V in range(1, 1 << n))


def name(part):
    return " | ".join("".join(str(i + 1) for i in members(c)) for c in sorted(part, key=lambda c: members(c)[0]))


def example():
    """記録の 4 人の例。書いていない連合は単独より下で横並び。"""
    n = 4
    listed = {0: [["124"], ["13"], ["1"]], 1: [["23"], ["124"], ["24"], ["2"]], 2: [["13"], ["23"], ["3"]], 3: [["4", "24", "124"]]}
    mask = lambda s: sum(1 << (int(ch) - 1) for ch in s)
    pref = []
    for i in range(n):
        ranks = {mask(c): r for r, group in enumerate(listed[i]) for c in group}
        pref.append({T: ranks.get(T, len(listed[i])) for T in range(1, 1 << n) if T >> i & 1})
    return n, pref


def main():
    began = time.perf_counter()
    n, pref = example()
    parts = [sorted(p) for p in partitions(range(n))]
    blocks = sis_blocks(n, parts)
    print(f"4 人の例: HGTCP {holds(n, pref, top_exists)}、HGWTCP {holds(n, pref, weak_top_exists)}、分割 {len(parts)} 個")
    print(f"  IS の分割 {sum(not is_moves(n, pref, p) for p in parts)} 個、SIS の分割 {sum(is_sis(pref, blocks[tuple(p)]) for p in parts)} 個")

    # IS の移動のつながり: 抜け出せない部分 (ほかへ出る移動が無い強連結成分) と、そこに入るまでの最も長い移動の数
    edges = {tuple(p): {tuple(q) for q in is_moves(n, pref, p)} for p in parts}
    reach = {p: set() for p in edges}
    for p in edges:
        stack = list(edges[p])
        while stack:
            q = stack.pop()
            if q not in reach[p]:
                reach[p].add(q)
                stack.extend(edges[q])
    sinks = {frozenset({p} | reach[p]) for p in edges if p in reach[p] and all(p in reach[q] for q in reach[p])}
    print(f"  抜け出せない部分 {len(sinks)} 個: " + " / ".join(f"{len(s)} 個の分割" for s in sinks))
    cycle = next(iter(sinks))
    order, p = [], min(cycle)
    while p not in order:
        order.append(p)
        p = next(iter(edges[p]))
    print(f"  その中の各分割から進める次の分割は 1 通りずつ: {all(len(edges[q]) == 1 for q in cycle)}。順に "
          + " → ".join(name(q) for q in order) + " → " + name(order[0]))
    outside = [p for p in edges if p not in cycle]
    print(f"  輪の外で輪になる所が無い: {all(p not in reach[p] for p in outside)}、どこからでも輪に届く: {all(reach[p] & cycle for p in outside)}")
    longest = {}
    def depth(p):  # 輪の外の p から、輪に入るまでの最も長い移動の数
        if p in cycle:
            return 0
        if p not in longest:
            longest[p] = 1 + max(depth(q) for q in edges[p])
        return longest[p]
    print(f"  輪に入るまでの最も長い移動の数 {max(depth(p) for p in outside)} (始めの分割 {name(max(outside, key=depth))})")

    # 1〜3 人の全部の弱順序の選好で、HGWTCP なのに SIS の分割が無い物を数える
    for m in (1, 2, 3):
        parts = [sorted(p) for p in partitions(range(m))]
        blocks = sis_blocks(m, parts)
        orders = [list(weak_orders([T for T in range(1, 1 << m) if T >> i & 1])) for i in range(m)]
        total = weak = strong = bad_sis = bad_is = 0
        for prof in itertools.product(*orders):
            total += 1
            if not holds(m, prof, weak_top_exists):
                continue
            weak += 1
            strong += holds(m, prof, top_exists)
            if not any(is_sis(prof, blocks[tuple(p)]) for p in parts):
                bad_sis += 1
            if all(is_moves(m, prof, p) for p in parts):
                bad_is += 1
        print(f"{m} 人: 選好の組 {total:,} 通り、HGWTCP {weak:,} (うち HGTCP {strong:,})、"
              f"HGWTCP なのに SIS が無い {bad_sis}、IS が無い {bad_is}")
    print(f"({time.perf_counter() - began:.0f} 秒)")


if __name__ == "__main__":
    main()
