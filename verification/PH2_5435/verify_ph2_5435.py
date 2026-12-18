"""PH2_5435 (AAAI 2026「Online Fair Allocations with Binary Valuations and Beyond」) Theorem 6 の反例を確かめる。

Theorem 6 は、1 人の評価が足し算で各品の価値が {a, b} (0 < a ≤ b)、残りの人の評価が同じ足し算の 0/1 の時、
会議版の Algorithm 3 が各到着時点で NW・EF1・MMS を満たすと言う。ここでは 2 人 (通常の人 A、特別な人 B) を扱う。
B の評価を a で割ると {1, r} (r = b/a ≥ 1) になる。この台本が調べるのは r > 1 で、r = 1 は記録の本文の作り方で補う。

1. 記録の例 (A は全部 1、B は届く順に 3,3,2,2,2,3,2,3 = 比 3/2) で、時点ごとの 2 人の MMS、それまでの全時点で
   MMS を満たし続けた配り方の数、最後の時点だけ満たす配り方の数。記録のもう 1 つの例 (5,5,2,2,2,2,2,5) も。
2. 固定の並びの最小性: A が全部 1、B が {1, r} の 2 人で、長さ 1〜8 のすべての固定の並びと、すべての r > 1 について、
   全部の到着時点で 2 人の MMS を満たす配分の履歴 (届いた時に渡し、後から移さない配り方) があるかを判定する。
   比べの向きが変わりうる r (a/b、1 ≤ b < a ≤ 8) と、それらで区切られる各開区間の代表の点を試す。
   A の評価に 0 を許す場合も、r > 1 について長さ 7 まで同じく調べる。
   (オンラインの 1 つの方策や Algorithm 3 そのものの失敗の長さではなく、固定の並びに配分の履歴が無い事の最小性)
使い方: python verify_ph2_5435.py
"""
import itertools
from fractions import Fraction as F


def mms_two(values):
    """2 人で分ける時の MMS: 2 つの束に分け、小さい方の束の最大。"""
    total = sum(values)
    best = 0
    for mask in range(1 << len(values)):
        s = sum(v for k, v in enumerate(values) if mask >> k & 1)
        best = max(best, min(s, total - s))
    return best


def prefix_counts(a_vals, b_vals):
    """長さ k ごとに、k までの全時点で 2 人の MMS を満たした配り方の数 (0 なら A、1 なら B に渡す)。"""
    counts = []
    for k in range(1, len(a_vals) + 1):
        ok = 0
        for assign in itertools.product((0, 1), repeat=k):
            if all(sum(a_vals[i] for i in range(t) if assign[i] == 0) >= mms_two(a_vals[:t]) and
                   sum(b_vals[i] for i in range(t) if assign[i] == 1) >= mms_two(b_vals[:t]) for t in range(1, k + 1)):
                ok += 1
        counts.append(ok)
    return counts


def final_only(a_vals, b_vals):
    """最後の時点だけ 2 人の MMS を満たす配り方の数。"""
    need_a, need_b = mms_two(a_vals), mms_two(b_vals)
    return sum(sum(a for a, x in zip(a_vals, assign) if x == 0) >= need_a and
               sum(b for b, x in zip(b_vals, assign) if x == 1) >= need_b
               for assign in itertools.product((0, 1), repeat=len(a_vals)))


MMS_MEMO = {}


def b_mms(low, high, r):
    """届いた品全体が、B にとって低い品 low 個 (価値 1) と高い品 high 個 (価値 r) からなる時の B の MMS。"""
    key = (low, high, r)
    if key not in MMS_MEMO:
        total = low + high * r
        MMS_MEMO[key] = max(min(x + y * r, total - x - y * r) for x in range(low + 1) for y in range(high + 1))
    return MMS_MEMO[key]


def step(states, counts, item, r):
    """品を 1 つ配った後の状態の集合。状態は、取った品についての (A の価値, B が取った低い品の数, B が取った高い品の数)。
    counts は、届いた品全体についての (A が 1 と見る品の数, B が低いと見る品の数, B が高いと見る品の数)。
    全部の到着時点の MMS を満たす状態だけ残す。"""
    a, h = item
    ones, low, high = counts[0] + a, counts[1] + 1 - h, counts[2] + h
    need_a, need_b = ones // 2, b_mms(low, high, r)
    nxt = set()
    for av, bl, bh in states:
        for s in ((av + a, bl, bh), (av, bl + 1 - h, bh + h)):  # A に渡す、B に渡す
            if s[0] >= need_a and s[1] + s[2] * r >= need_b:
                nxt.add(s)
    return nxt, (ones, low, high)


def dead_ends(alphabet, max_len, r):
    """全時点で MMS を満たす配り方が無くなる最初の並びを全部 (並びの頭を共有する深さ優先)。
    品の型は (A の評価 0/1, B が高い品か 0/1)。"""
    found = []
    stack = [((), {(0, 0, 0)}, (0, 0, 0))]
    while stack:
        seq, states, counts = stack.pop()
        if len(seq) == max_len:
            continue
        for item in alphabet:
            nxt, ncounts = step(states, counts, item, r)
            if nxt:
                stack.append((seq + (item,), nxt, ncounts))
            else:
                found.append(seq + (item,))
    return found


def test_ratios(limit):
    """比べの向きが変わる r = a/b (1 ≤ b < a ≤ limit) と、その間・その先の点。"""
    crit = sorted({F(a, b) for b in range(1, limit + 1) for a in range(b + 1, limit + 1)})
    points = [(F(1) + crit[0]) / 2] + crit + [(x + y) / 2 for x, y in zip(crit, crit[1:])] + [crit[-1] + 1]
    return sorted(set(points))


def main():
    for b_vals in ((3, 3, 2, 2, 2, 3, 2, 3), (5, 5, 2, 2, 2, 2, 2, 5)):
        a_vals = (1,) * len(b_vals)
        print(f"例 B = {b_vals} (A は全部 1)")
        print(f"  時点ごとの MMS: A {[mms_two(a_vals[:t]) for t in range(1, 9)]}、B {[mms_two(b_vals[:t]) for t in range(1, 9)]}")
        print(f"  それまでの全時点で満たした配り方の数: {prefix_counts(a_vals, b_vals)}")
        print(f"  最後の時点だけ満たす配り方の数: {final_only(a_vals, b_vals)} (全部で {2 ** len(b_vals)})")

    ratios = test_ratios(8)
    print(f"最小性 (A は全部 1、B は {{1, r}})。試した r は {len(ratios)} 点 (a/b、1 ≤ b < a ≤ 8 とその間・その先)")
    shortest = {}
    for r in ratios:
        ends = dead_ends([(1, 0), (1, 1)], 8, r)
        if ends:
            shortest[r] = min(ends, key=len)
    lengths = sorted({len(s) for s in shortest.values()})
    print(f"  配り方の無い並びがある r の点 {len(shortest)}、その並びの最短の長さ {lengths}")
    for r, seq in sorted(shortest.items()):
        print(f"    r = {r}: 例 B = {tuple(str(r) if h else '1' for _, h in seq)}")

    ratios7 = test_ratios(7)
    found = sum(len(dead_ends([(0, 0), (0, 1), (1, 0), (1, 1)], 7, r)) for r in ratios7)
    print(f"A に 0 を許した型で、長さ 7 までに配り方の無くなる並び: {found} 個 (試した r は {len(ratios7)} 点)")


if __name__ == "__main__":
    main()
