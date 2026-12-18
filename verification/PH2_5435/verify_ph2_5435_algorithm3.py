"""PH2_5435 (AAAI 2026「Online Fair Allocations with Binary Valuations and Beyond」) の Algorithm 3 (Adapted-Picking) を、
擬似コードの行のとおりに動かして、Theorem 6 の「NW・EF1・MMS を満たす配分を計算する」が崩れる入力を探す。

型: 通常の人 (同じ足し算の 0/1 の評価) と特別な人 n (各品が a か b、0 < a ≤ b)。a = 1、b = r に縮めて書く。
Algorithm 3: 品 e が届くたびに、通常の人の中で品の数が最も少ない i_min (同数なら番号の小さい人) を選び、
  行 4: 通常の評価が 0 なら n に渡す。
  行 7〜12: v_n(e) = b なら、v_imin(A_n) ≤ v_imin(A_imin) の時 n に、そうでなければ i_min に渡す。
  行 13〜18: v_n(e) = a なら、v_imin(A_n) > v_imin(A_imin) の時 i_min に、そうでなければ n に渡す。
  (a = b の時は、どの品も v_n(e) = b の側に入る)
確かめる事: 届くたびの配分が NW・EF1・MMS を満たすか。
1. 2 人で特別な人の価値が 1, r, 1, r の 4 品 (通常の人は全部 1)。
2. 2 人と 3 人で、品の型 (通常の評価 0/1、特別な人の a/b) の全部の並びを短い順に試し、MMS と EF1 が初めて崩れる長さ。
使い方: python verify_ph2_5435_algorithm3.py
"""
import itertools
from fractions import Fraction as F


def algorithm3(items, n, r):
    """items は (通常の評価 0/1, 特別な人に高い品か)。届くたびの配分 (人ごとの品の番号の list) を順に返す。"""
    bundles = [[] for _ in range(n)]  # 番号 n-1 が特別な人
    normal = lambda bundle: sum(items[x][0] for x in bundle)  # 通常の人どうしは同じ評価
    for e, (v0, high) in enumerate(items):
        imin = min(range(n - 1), key=lambda i: (len(bundles[i]), i))  # 行 3
        if v0 == 0:  # 行 4〜5
            bundles[n - 1].append(e)
        elif high or r == 1:  # 行 7〜12 (a = b なら v_n(e) は b と等しい)
            (bundles[n - 1] if normal(bundles[n - 1]) <= normal(bundles[imin]) else bundles[imin]).append(e)
        else:  # 行 13〜18
            (bundles[imin] if normal(bundles[n - 1]) > normal(bundles[imin]) else bundles[n - 1]).append(e)
        yield [list(b) for b in bundles]


def value(i, n, items, bundle, r):
    return sum(items[x][0] for x in bundle) if i < n - 1 else sum(r if items[x][1] else 1 for x in bundle)


def mms(i, n, items, upto, r):
    """人 i の MMS: 届いた品を n 個の束に分け、最も小さい束の価値の最大。"""
    best = 0
    for labels in itertools.product(range(n), repeat=upto):
        best = max(best, min(value(i, n, items, [x for x in range(upto) if labels[x] == k], r) for k in range(n)))
    return best


def first_failure(items, n, r):
    """届くたびに確かめ、最初に崩れた (時点, 種類, 人) を返す。崩れなければ None。"""
    for t, bundles in enumerate(algorithm3(items, n, r), start=1):
        for i in range(n):
            mine = value(i, n, items, bundles[i], r)
            if mine < mms(i, n, items, t, r):
                return t, "MMS", i
            for j in range(n):
                if j != i and bundles[j]:
                    other = value(i, n, items, bundles[j], r) - max(value(i, n, items, [g], r) for g in bundles[j])
                    if mine < other:
                        return t, "EF1", i
        if any(items[x][0] == 0 and x not in bundles[n - 1] for x in range(t)):
            return t, "NW", None
    return None


def main():
    name = lambda i, n: "特別な人" if i == n - 1 else f"通常の人 {i + 1}"
    print("1. 2 人、通常の人は全部 1、特別な人は届く順に 1, r, 1, r")
    for r in (F(1), F(5, 4), F(3, 2), F(2), F(3), F(10)):
        items = [(1, False), (1, True), (1, False), (1, True)]
        bundles = list(algorithm3(items, 2, r))[-1]
        fail = first_failure(items, 2, r)
        print(f"  r = {r}: 通常の人 {[x + 1 for x in bundles[0]]}、特別な人 {[x + 1 for x in bundles[1]]} "
              f"(特別な人の価値 {value(1, 2, items, bundles[1], r)}、MMS {mms(1, 2, items, 4, r)})、"
              + (f"時点 {fail[0]} で {name(fail[2], 2)} の {fail[1]} が崩れる" if fail else "崩れない"))
    print("2. 全部の並びを短い順に試し、初めて崩れる長さ (品の型 4 種: 通常の評価 0/1 × 特別な人の a/b)")
    kinds = [(v0, h) for v0 in (0, 1) for h in (False, True)]
    for n, longest in ((2, 6), (3, 5)):
        for r in (F(1), F(3, 2), F(2), F(3)):
            found = {}
            for length in range(1, longest + 1):
                for items in itertools.product(kinds, repeat=length):
                    fail = first_failure(list(items), n, r)
                    if fail and fail[0] == length and fail[1] not in found:
                        found[fail[1]] = (length, items, fail)
            text = "、".join(f"{k} は長さ {v[0]} (例: 通常 {[i[0] for i in v[1]]}、特別 {['b' if i[1] else 'a' for i in v[1]]})"
                            for k, v in sorted(found.items())) or f"長さ {longest} まで崩れない"
            print(f"  {n} 人、r = {r}: {text}")


if __name__ == "__main__":
    main()
