"""PH2_6855 (IJCAI 2026「Beyond the Common Ranking Property」) の Algorithm 3 を、Algorithm 1 (VERIFYWEAKTOP)・
Algorithm 2 (FINDWEAKTOP) と合わせて擬似コードの行のとおりに動かし、Theorem 2 の後半「SIS の分割を Algorithm 3 で計算できる」が
崩れる入力を探す。

入力の形 (論文 §2 の IRCL): 人 i の表は、単独以上に好きな連合を好きな順に並べた鎖。同じくらい好きな連合の並び順は入力しだい。
Algorithm 2 は人を順に見て、その人の表の先頭と同じくらい好きな連合を順に Algorithm 1 で確かめ、最初に通った連合を返す。
Algorithm 3 はそれを固定して残りの人で繰り返す。2 回目からの「今の人の集まり V」の中の連合だけを見る (論文の実装の注記の読み)。
1. 2 人の例: 1 は {1} と {1,2} が同じくらい、2 は {1,2} が {2} より好き。同点の並び順で出力がどう変わるか。
2. 2 人の全部の選好 (9 通り) と 3 人の全部の選好 (421,875 通り) のうち HGWTCP を満たす物で、同点の並び順と人を見る順の
   どれかで出力が SIS でない (IS でもない) 物の数。3 人は全部の組み合わせを試すと重いので、人を見る順は番号順だけにし、
   同点は人ごとに表の先頭の組だけを並べ替える (= 3 人の数は下限)。
使い方: python verify_ph2_6855_algorithm3.py   (verify_ph2_6855.py と同じフォルダに置く)
"""
import itertools
import time

from verify_ph2_6855 import holds, is_moves, is_sis, members, partitions, sis_blocks, weak_orders, weak_top_exists


def ircl(i, pref, n, order):
    """人 i の表: 単独以上に好きな連合を好きな順に。同点の中は order (連合の並べ替えの鍵) の順。"""
    alone = pref[i][1 << i]
    good = [T for T in range(1, 1 << n) if T >> i & 1 and pref[i][T] <= alone]
    return sorted(good, key=lambda T: (pref[i][T], order.get(T, 0)))


def verify(S, V, tables, pref):
    """Algorithm 1: 層を作れれば層の list、作れなければ []。T は今の V の中の連合だけを見る。"""
    assigned, rest, layers = 0, S, []
    while rest:
        layer = 0
        for i in members(rest):
            if all(T & assigned for T in tables[i] if not T & ~V and pref[i][T] < pref[i][S]):
                layer |= 1 << i
        if not layer:
            return []
        layers.append(layer)
        assigned |= layer
        rest &= ~layer
    return layers


def find(V, tables, pref, scan):
    """Algorithm 2: 人を scan の順に見て、表の先頭と同じくらい好きな連合を順に確かめる。"""
    for i in scan:
        if not V >> i & 1:
            continue
        chain = [T for T in tables[i] if not T & ~V]
        for S in chain:
            if pref[i][S] != pref[i][chain[0]]:
                break
            if verify(S, V, tables, pref):
                return S
    raise RuntimeError("弱いトップ連合が見つからない")


def algorithm3(n, pref, orders, scan):
    """Algorithm 3: 見つけた弱いトップ連合を固定し、残りの人で繰り返す。"""
    tables = [ircl(i, pref, n, orders[i]) for i in range(n)]
    rest, part = (1 << n) - 1, []
    while rest:
        S = find(rest, tables, pref, scan)
        part.append(S)
        rest &= ~S
    return sorted(part)


def tie_orders(i, pref, n, only_top):
    """人 i の表の同点の並び順を全部 (only_top なら先頭の同点の組だけ)。連合 → 鍵 の辞書で返す。"""
    alone = pref[i][1 << i]
    good = [T for T in range(1, 1 << n) if T >> i & 1 and pref[i][T] <= alone]
    groups = {}
    for T in good:
        groups.setdefault(pref[i][T], []).append(T)
    keys = sorted(groups)
    choices = [list(itertools.permutations(groups[k])) if (not only_top or k == keys[0]) else [tuple(groups[k])] for k in keys]
    for combo in itertools.product(*choices):
        yield {T: pos for perm in combo for pos, T in enumerate(perm)}


def name(part):
    return " | ".join("".join(str(i + 1) for i in members(c)) for c in sorted(part, key=lambda c: members(c)[0]))


def main():
    began = time.perf_counter()
    n = 2
    pref = [{0b01: 0, 0b11: 0}, {0b11: 0, 0b10: 1}]  # 1: {1} ~ {1,2}、2: {1,2} > {2}
    parts = [sorted(p) for p in partitions(range(n))]
    blocks = sis_blocks(n, parts)
    print(f"1. 2 人の例 (1: {{1}} ~ {{1,2}}、2: {{1,2}} > {{2}})。HGTCP は満たす: {holds(n, pref, weak_top_exists)}")
    for first in (0b01, 0b11):
        orders = [{first: 0, (0b11 if first == 0b01 else 0b01): 1}, {}]
        part = algorithm3(n, pref, orders, scan=[0, 1])
        print(f"  1 の表の同点で {name([first])} が先: 出力 {name(part)}、IS {not is_moves(n, pref, part)}、"
              f"SIS {is_sis(pref, blocks[tuple(part)])}")
    print(f"  SIS の分割: {[name(p) for p in parts if is_sis(pref, blocks[tuple(p)])]}")

    for n, only_top, all_scans in ((2, False, True), (3, True, False)):
        scans = list(itertools.permutations(range(n))) if all_scans else [tuple(range(n))]
        parts = [sorted(p) for p in partitions(range(n))]
        blocks = sis_blocks(n, parts)
        orders_list = [list(weak_orders([T for T in range(1, 1 << n) if T >> i & 1])) for i in range(n)]
        total = bad = no_is = 0
        example = None
        for prof in itertools.product(*orders_list):
            if not holds(n, prof, weak_top_exists):
                continue
            total += 1
            hit = False
            for ties in itertools.product(*(list(tie_orders(i, prof, n, only_top)) for i in range(n))):
                for scan in scans:
                    part = algorithm3(n, prof, ties, list(scan))
                    if not is_sis(prof, blocks[tuple(part)]):
                        hit = True
                        no_is += bool(is_moves(n, prof, part))
                        example = example or (prof, part)
                        break
                if hit:
                    break
            bad += hit
        print(f"2. {n} 人: HGWTCP を満たす選好 {total:,} 通りのうち、同点の並び順と人を見る順のどれかで出力が SIS でない物 {bad:,} 通り"
              f" (そのうち IS でもない物 {no_is:,})" + ("、同点は表の先頭の組だけ並べ替え" if only_top else "")
              + ("、人を見る順は番号順だけ" if not all_scans else ""))
    print(f"({time.perf_counter() - began:.0f} 秒)")


if __name__ == "__main__":
    main()
