"""PH4_0021: 反例 A を、論文の Figure 4 と同じ次元の比 (p/d = 64, n/d = 8) で確かめる。Python 3 の標準ライブラリだけで動く。

入力の分布・活性化関数・拡散の時刻は反例 A のまま (s_t^2 = 27/4, v_t^2 = 5/4)。
実際の行列の側: 等方的なずれ 63/8 から q(-1) <= 1/(1 + 63/8) = 8/71。このずれは次元の比によらない。
定理の側: 式 (19) に q を掛けて P で割り、r, s >= 0 と H >= 1 + (P v_t^2 / N) q を使うと
    (P - 1)/P <= (1 + s_t^2) q + v_t^2 q / (1 + (P v_t^2 / N) q)
右辺は q について増えるので、q <= 8/71 なら右辺は q = 8/71 の値以下になり、左辺に届かない。
"""
from fractions import Fraction as Fr

P, N = 64, 8
s2, v2 = Fr(27, 4), Fr(5, 4)
q_max = 1 / (1 + Fr(63, 8))
assert q_max == Fr(8, 71)
need = Fr(P - 1, P)
k = P * v2 / N
assert k == 10
bound = (1 + s2) * q_max + v2 * q_max / (1 + k * q_max)
assert bound == Fr(62, 71) + Fr(10, 151)
print(f"theorem needs >= {need} = {float(need):.6f}")
print(f"actual matrix gives <= {bound} = {float(bound):.6f}")
assert need > bound
print("PASS: 63/64 <= 62/71 + 10/151 is false, so eq. (19) cannot hold at P = 64, N = 8")
