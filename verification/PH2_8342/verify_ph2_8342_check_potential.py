# PH2_8342 Theorem 3 (p.3) の確かめ。
# 2 つの試料 (別の束) が同じ特徴 f(X1) = f(X2) を持ち、ラベルが違う (y1 != y2)。損失は交差エントロピー。
# 各試料 (プレイヤー) の戦略 s_i はパラメータへの変更、パラメータは W0 + s1 + s2、
# 支払い U_i は自分の束の損失 (小さくしたい)。Theorem 3 は「none-potential game」と言う。
# ここでは厳密ポテンシャル P(s1,s2) = U1(s1,s2) + (z_{y1} - z_{y2})(s2) を示す。
import numpy as np
import sympy as sp

# ---- 2 値・1 次元 (記号で厳密に) ----
s1, s2, t0, d1, d2 = sp.symbols('s1 s2 theta0 d1 d2', real=True)
th = t0 + s1 + s2
U1 = sp.log(1 + sp.exp(-th))       # y1 = +1、特徴 1
U2 = sp.log(1 + sp.exp(th))        # y2 = -1、同じ特徴
P = U1 + s2
dev1 = (U1.subs(s1, s1 + d1) - U1) - (P.subs(s1, s1 + d1) - P)
dev2 = (U2.subs(s2, s2 + d2) - U2) - (P.subs(s2, s2 + d2) - P)
print('binary: player1 identity residual =', sp.simplify(sp.expand_log(sp.simplify(dev1), force=True)))
r2 = sp.simplify(sp.expand(sp.logcombine(dev2, force=True)))
print('binary: player2 identity residual =', sp.simplify(r2.rewrite(sp.exp)))
# 数値でも
f2 = sp.lambdify((s1, s2, t0, d2), dev2)
rng = np.random.default_rng(0)
print('binary: max |residual| over random points =',
      max(abs(f2(*rng.normal(size=3) * 3, rng.normal() * 3)) for _ in range(1000)))

# ---- 3 クラス・特徴 2 次元・線形の頭 (数値) ----
K, D = 3, 2
phi = np.array([0.7, -1.3])     # f(X1) = f(X2) = phi
y1, y2 = 0, 2
W0 = rng.normal(size=(K, D))


def ce(W, y):
    z = W @ phi
    m = z.max()
    return m + np.log(np.exp(z - m).sum()) - z[y]


def U(i, S1, S2):
    W = W0 + S1 + S2
    return ce(W, y1 if i == 1 else y2)


def Pot(S1, S2):
    z = S2 @ phi
    return U(1, S1, S2) + (z[y1] - z[y2])


worst = 0.0
for _ in range(2000):
    S1, S2, T1, T2 = (rng.normal(size=(K, D)) * 2 for _ in range(4))
    r1 = (U(1, T1, S2) - U(1, S1, S2)) - (Pot(T1, S2) - Pot(S1, S2))
    r2 = (U(2, S1, T2) - U(2, S1, S2)) - (Pot(S1, T2) - Pot(S1, S2))
    worst = max(worst, abs(r1), abs(r2))
print('3-class: max |U_i difference - P difference| over 2000 random deviations =', worst)

# ---- 「Case Two (Pa ∝ -Pb) は potential game にならない」の確かめ ----
# Pa = log(1+e^{-theta}) は狭義単調減少、Pb = -Pa。順序ポテンシャル P = s1 - s2 の符号が全ての一方的な変更と一致するか。
Pa = lambda x: np.log1p(np.exp(-x))
bad = 0
for _ in range(20000):
    a, b, a2, b2 = rng.normal(size=4) * 3
    # プレイヤー 1 (Pa を小さくしたい) が a -> a2
    du = Pa(a2 + b) - Pa(a + b)
    dp = (-(a2) - b) - (-(a) - b)  # P = -s1 + s2 を使う: Pa 減少 <=> theta 増加 <=> s1 増加 <=> P 減少
    bad += np.sign(du) != np.sign(dp)
    # プレイヤー 2 (-Pa を小さくしたい) が b -> b2
    du = -Pa(a + b2) + Pa(a + b)
    dp = (-a + b2) - (-a + b)
    bad += np.sign(du) != np.sign(dp)
print('Case Two (Pa = -Pb, monotone): sign mismatches of ordinal potential P = s2 - s1:', bad, 'of 40000')

# ---- Lemma 1 の「正か負の相関のどちらか」 ----
# Pa = log(1+e^{-t1}), Pb = log(1+e^{-t2}) (別の束の試料が別の特徴を持つ線形モデル)
Pa2 = lambda t: np.log1p(np.exp(-t[0]))
Pb2 = lambda t: np.log1p(np.exp(-t[1]))
t = np.zeros(2)
for e in [np.array([1e-3, 1e-3]), np.array([1e-3, -1e-3])]:
    print('Lemma1 direction', e, 'dPa sign', np.sign(Pa2(t + e) - Pa2(t)), 'dPb sign', np.sign(Pb2(t + e) - Pb2(t)))
