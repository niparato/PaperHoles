"""PH2_5435 の値比ごとの最短の長さ (固定の並びとオンライン) を、verify_ph2_5435_ratios.py とは別に書いて確かめる。

2 人で、A は全部の品を 1、B は低い品 (L) を 1・高い品 (H) を r (r ≥ 1) と見る。品は 1 個ずつ届き、届いた時に
どちらかへ渡して後から移さない。全部の到着時点で 2 人とも MMS を満たす事を求める。
  F(r): 配分の履歴 (全部の到着時点で 2 人の MMS を満たす配り方) が 1 つも無い固定の並びの最短の長さ
  G(r): 配り方を見てから次の品を選ぶ相手が、どの決定的なオンラインの方策も負かせる最短の長さ
主張: 整数の r では F = G = ∞、そうでない r では F = G = max(8, 2⌊r⌋ + 4)。
長さ N まで、比べの向きが変わりうる全部の比 (p/q、p + q ≤ N) と、その間の開区間の代表、一番上の境目より上の 1 点で:
  1. F と G を別々の探索で求め、主張の式と比べる
  2. 下界の証明の 2 品ずつの方策の最初の失敗が、整数の r では N までに無く、そうでない r では F と同じ時点
  3. その方策で「d = 0 で L を先に B へ渡すしかない時点」が、整数の r では無く、そうでない r では 2⌊r⌋ + 3 より前に無い
  4. 貪欲な方策 (H は B、L は A を先に試す) が、配分の履歴がある全部の並びで失敗しない
  5. 反例の族 L^{2k}HHLH (1 < r < 2 では LLHHLHLH) に配分の履歴が無く、配り方の数が 2^min(⌈t/2⌉, k) で続いて最後に 0
  6. 偶奇の補題: H が偶数個・L が奇数個の時、2 つの束の差の絶対値の最小 δ は、整数の r で 1 以上、
     そうでない r で 1 未満なら L が 2⌊r⌋ + 1 個以上・H が 2 個以上
  7. 高低が見えず尺度も分からない時: L H L H と H L L H は最初の品の値が同じだが、配分の履歴の最初の渡し先が
     A だけと B だけに分かれる (4 品で負ける)。A・B・B と渡せば 3 品までどの並びも通る
  8. 2 人で評価が負でない足し算なら、MMS を満たす人は EF1 も満たす (6 品・値 0〜3 の総当たり)
使い方: python verify_ph2_5435_shortest.py [N]   (N の既定は 30)
"""
import sys
from fractions import Fraction
from functools import lru_cache
from itertools import product

N = int(sys.argv[1]) if len(sys.argv) > 1 else 30
STEPS = ((1, 0, "H"), (0, 1, "L"))  # 届く品の (H の増え, L の増え, 名前)


def ratios(n):
    """比べの向きが変わりうる比と 1、その間の開区間の代表、一番上の境目より上の 1 点。
    長さ n までの並びでは、B の見る 2 つの価値 (共通の品を消すと H が q 個以下・L が p 個以下、p + q ≤ n) の
    大小が入れ替わる r は p/q に限るので、これで全部の r の振る舞いを尽くす。"""
    cuts = sorted({Fraction(1)} | {Fraction(p, q) for q in range(1, n) for p in range(q + 1, n - q + 1)})
    return sorted(cuts + [(a + b) / 2 for a, b in zip(cuts, cuts[1:])] + [cuts[-1] + 1])


def predicted(r):
    return None if r.denominator == 1 else max(8, 2 * (r.numerator // r.denominator) + 4)


def family(r):
    k = r.numerator // r.denominator
    return "LLHHLHLH" if k == 1 else "L" * (2 * k) + "HHLH"


class Model:
    """B の価値は L を q、H を p とする整数の目盛り (r = p/q) で数える。状態は A が持つ (H の数, L の数)。"""

    def __init__(self, r):
        self.r, self.hi, self.lo = r, r.numerator, r.denominator
        self.memo = {}

    def mms(self, h, l):
        """届いた品が H h 個・L l 個の時の B の MMS (2 つの束に分けた小さい方の最大)。"""
        if (h, l) not in self.memo:
            tot = h * self.hi + l * self.lo
            self.memo[h, l] = max(min(v, tot - v) for v in (y * self.hi + x * self.lo
                                                            for y in range(h + 1) for x in range(l + 1)))
        return self.memo[h, l]

    def ok(self, h, l, ha, la):
        """時点 h + l で A が H ha 個・L la 個を持ち、残りを B が持つ配り方が 2 人の MMS を満たすか。"""
        return ha + la >= (h + l) // 2 and (h - ha) * self.hi + (l - la) * self.lo >= self.mms(h, l)

    def fixed(self, n):
        """F: 配分の履歴が無い固定の並びの最短の長さとその並び (n までに無ければ None, None)。
        並びごとに、そこまで生き残る A の持ち方の集合を全部持って進む (同じ集合になる並びはまとめる)。"""
        level = {(0, 0, frozenset({(0, 0)})): ""}
        for t in range(1, n + 1):
            nxt = {}
            for (h, l, holds), word in level.items():
                for dh, dl, name in STEPS:
                    h2, l2 = h + dh, l + dl
                    new = frozenset(s for ha, la in holds for s in ((ha + dh, la + dl), (ha, la)) if self.ok(h2, l2, *s))
                    if not new:
                        return t, word + name
                    nxt.setdefault((h2, l2, new), word + name)
            level = nxt
        return None, None

    def adaptive(self, n):
        """G: 相手が次の品を選び、方策が渡し先を選ぶ遊びで、相手が強いられる最も早い負けの時点 (n までに無ければ None)。"""
        never = n + 1

        @lru_cache(maxsize=None)
        def lose(h, l, ha, la):
            if h + l == n:
                return never
            worst = never
            for dh, dl, _ in STEPS:
                h2, l2 = h + dh, l + dl
                outs = [lose(h2, l2, *s) for s in ((ha + dh, la + dl), (ha, la)) if self.ok(h2, l2, *s)]
                worst = min(worst, max(outs) if outs else h + l + 1)
            return worst

        result = lose(0, 0, 0, 0)
        return None if result == never else result

    def pair_policy(self, n):
        """下界の証明の方策を全部の並びに当てる。組の先の品は、H か d ≠ 0 なら B、L で d = 0 なら A に渡して B が
        MMS を満たす限り A、満たせなければ B (この時点を「強いられた時点」とする)。組の後の品はもう一人へ。
        d は B の H の数 − A の H の数。返すのは (最初の失敗の時点, 最初の強いられた時点)、無ければ None。"""
        states, forced = {(0, 0, 0, 0)}, None
        for t in range(1, n + 1):
            nxt = set()
            for h, l, ha, la in states:
                d = (h - ha) - ha
                for dh, dl, _ in STEPS:
                    h2, l2 = h + dh, l + dl
                    to_a, to_b = (ha + dh, la + dl), (ha, la)
                    if t % 2:
                        if dh or d != 0:
                            s = to_b
                        elif self.ok(h2, l2, *to_a):
                            s = to_a
                        else:
                            s, forced = to_b, t if forced is None else min(forced, t)
                    else:
                        s = to_a if ha + la < (h - ha) + (l - la) else to_b
                    if not self.ok(h2, l2, *s):
                        return t, forced
                    nxt.add((h2, l2) + s)
            states = nxt
        return None, forced

    def greedy_fails(self, n):
        """配分の履歴がある並びで貪欲な方策 (H は B、L は A を先に試し、MMS を満たせる方へ) が失敗した最初の
        (時点, 並び)。無ければ None。配分の履歴が無くなった並びはその先も無いので、そこで打ち切る。"""
        level = {(0, 0, frozenset({(0, 0)}), (0, 0)): ""}
        for t in range(1, n + 1):
            nxt = {}
            for (h, l, holds, g), word in level.items():
                for dh, dl, name in STEPS:
                    h2, l2 = h + dh, l + dl
                    new = frozenset(s for ha, la in holds for s in ((ha + dh, la + dl), (ha, la)) if self.ok(h2, l2, *s))
                    if not new:
                        continue
                    to_a, to_b = (g[0] + dh, g[1] + dl), g
                    pick = next((s for s in ((to_b, to_a) if dh else (to_a, to_b)) if self.ok(h2, l2, *s)), None)
                    if pick is None:
                        return t, word + name
                    nxt.setdefault((h2, l2, new, pick), word + name)
            level = nxt
        return None

    def histories(self, word):
        """並びの各時点までの全部の時点で 2 人の MMS を満たし続けた配り方の数。"""
        counts, h, l, out = {(0, 0): 1}, 0, 0, []
        for name in word:
            dh, dl = (1, 0) if name == "H" else (0, 1)
            h, l = h + dh, l + dl
            nxt = {}
            for (ha, la), c in counts.items():
                for s in ((ha + dh, la + dl), (ha, la)):
                    if self.ok(h, l, *s):
                        nxt[s] = nxt.get(s, 0) + c
            counts = nxt
            out.append(sum(counts.values()))
        return out

    def first_recipients(self, word):
        """並びの配分の履歴 (全部の到着時点で 2 人の MMS) の、最初の品の渡し先の集合。"""
        found = set()
        for who in product("AB", repeat=len(word)):
            h = l = ha = la = 0
            for name, w in zip(word, who):
                dh, dl = (1, 0) if name == "H" else (0, 1)
                h, l = h + dh, l + dl
                ha, la = (ha + dh, la + dl) if w == "A" else (ha, la)
                if not self.ok(h, l, ha, la):
                    break
            else:
                found.add(who[0])
        return found

    def delta(self, h, l):
        """H h 個・L l 個を 2 つの束に分けた時の、B の見る束の価値の差の絶対値の最小 (L を 1 とする)。"""
        return min(abs(Fraction((2 * y - h) * self.hi + (2 * x - l) * self.lo, self.lo))
                   for y in range(h + 1) for x in range(l + 1))


def need(cond, detail):
    if not cond:
        raise AssertionError(detail)


def check_ratio(r, n):
    m = Model(r)
    k = r.numerator // r.denominator
    f, word = m.fixed(n)
    g = m.adaptive(n)
    fail, forced = m.pair_policy(n)
    p = predicted(r)
    want = p if p is not None and p <= n else None
    need(f == g == fail == want, ("F・G・2 品ずつの方策の失敗が式と合わない", r, f, g, fail, want, word))
    if r.denominator == 1:
        need(forced is None, ("整数の r で強いられた時点がある", r, forced))
    else:
        need(forced is None or forced >= 2 * k + 3, ("強いられた時点が 2k+3 より前", r, forced))
    greedy = m.greedy_fails(n)
    need(greedy is None, ("貪欲な方策が配分の履歴のある並びで失敗", r, greedy))
    for h in range(0, n + 1, 2):
        for l in range(1, n + 1 - h, 2):
            dl = m.delta(h, l)
            if r.denominator == 1:
                need(dl >= 1, ("整数の r で δ < 1", r, h, l, dl))
            elif dl < 1:
                need(l >= 2 * k + 1 and h >= 2, ("δ < 1 なのに L か H が足りない", r, h, l, dl))
    if r > 1:
        need(m.first_recipients("LHLH") == {"A"} and m.first_recipients("HLLH") == {"B"}, ("高低が見えない例", r))
        for word3 in product("LH", repeat=3):
            h = l = ha = la = 0
            for name, w in zip(word3, "ABB"):
                dh, dl = (1, 0) if name == "H" else (0, 1)
                h, l = h + dh, l + dl
                ha, la = (ha + dh, la + dl) if w == "A" else (ha, la)
                need(m.ok(h, l, ha, la), ("A・B・B が 3 品までで失敗", r, word3))
    if want is not None:
        w = family(r)
        counts = m.histories(w)
        need(len(w) == want and counts[-1] == 0 and all(counts[:-1]), ("反例の族", r, w, counts))
        need(counts == [2 ** min((t + 1) // 2, k) for t in range(1, len(w))] + [0], ("配り方の数", r, w, counts))
    return f, g, fail, forced


def check_ef1():
    """2 人・負でない足し算の評価で、全部の品の MMS 以上の束を持つ人は、相手の束から 1 品除けば羨まない。"""
    cases = 0
    for m in range(1, 7):
        for vals in product(range(4), repeat=m):
            tot = sum(vals)
            sums = [sum(v for i, v in enumerate(vals) if mask >> i & 1) for mask in range(1 << m)]
            mms = max(min(s, tot - s) for s in sums)
            for mask in range(1 << m):
                mine, other = sums[mask], tot - sums[mask]
                if mine < mms:
                    continue
                rest = [vals[i] for i in range(m) if not mask >> i & 1]
                need(mine >= other or any(mine >= other - v for v in rest), ("EF1", vals, mask))
                cases += 1
    return cases


def main():
    print(f"N = {N} (この長さまでの並びを全部調べる。None は N までに無い事)")
    print("r     F    G    2品ずつの方策の最初の失敗  強いられた最初の時点  反例の族          配り方の数")
    for r in map(Fraction, ("1", "3/2", "2", "5/2", "3", "7/2", "4", "9/2", "5", "11/2", "13/2", "15/2")):
        f, g, fail, forced = check_ratio(r, N)
        w = family(r) if predicted(r) and predicted(r) <= N else "-"
        counts = Model(r).histories(w) if w != "-" else "-"
        print(f"{str(r):5} {str(f):4} {str(g):4} {str(fail):26} {str(forced):20} {w:17} {counts}")
    points = ratios(N)
    for r in points:
        check_ratio(r, N)
    print(f"PASS: 1 から {points[-1]} までの {len(points)} 個の比で、F = G = 2 品ずつの方策の最初の失敗 = 式 "
          f"(N = {N} を超える物は None)")
    print("PASS: 同じ比で、整数の r では強いられた時点が無く、そうでない r では 2⌊r⌋+3 より前に無い")
    print("PASS: 同じ比で、配分の履歴がある全部の並びで貪欲な方策が失敗しない")
    print("PASS: 同じ比で、偶奇の補題 (H が偶数個・L が奇数個の時の δ)")
    print("PASS: r > 1 の同じ比で、高低が見えない時の L H L H・H L L H の最初の渡し先は A だけ・B だけ、A・B・B は 3 品まで通る")
    print("PASS: 反例の族に配分の履歴が無く、配り方の数は 2^min(⌈t/2⌉, ⌊r⌋) で続いて最後に 0 (N までの比で)")
    print(f"PASS: MMS を満たす束は EF1 も満たす ({check_ef1():,} 通りの評価と束で)")


if __name__ == "__main__":
    main()
