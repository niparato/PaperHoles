# PH2_8342 反対尋問: Theorem 3 / Case Two を、前の台本に頼らずに確かめ直す。
# ゲームの読み方: 戦略 s_i はパラメータへの変更、theta = theta0 + s1 + s2、支払い U_i は自分の束の損失 (小さくしたい)。
import itertools
import random

import numpy as np
import sympy as sp

print('=== 1. 線形の頭 (多クラス, 特徴は同じ phi, ラベルは違う) で厳密ポテンシャルが立つか (記号計算) ===')
K, D = 3, 2
W0 = sp.Matrix(K, D, lambda i, j: sp.Symbol(f'w{i}{j}'))
S1 = sp.Matrix(K, D, lambda i, j: sp.Symbol(f'a{i}{j}'))
S2 = sp.Matrix(K, D, lambda i, j: sp.Symbol(f'b{i}{j}'))
T1 = sp.Matrix(K, D, lambda i, j: sp.Symbol(f'c{i}{j}'))  # player 1 の別の戦略
T2 = sp.Matrix(K, D, lambda i, j: sp.Symbol(f'd{i}{j}'))  # player 2 の別の戦略
phi = sp.Matrix([sp.Symbol('p0'), sp.Symbol('p1')])
y1, y2 = 0, 2


def CE(W, y):
    z = W * phi
    return sp.log(sum(sp.exp(z[k]) for k in range(K))) - z[y]


def U1(s1, s2):
    return CE(W0 + s1 + s2, y1)


def U2(s1, s2):
    return CE(W0 + s1 + s2, y2)


def P(s1, s2):
    # U1 に「player 2 の戦略だけに依る 1 次の項」を足す
    return U1(s1, s2) + ((s2 * phi)[y1] - (s2 * phi)[y2])


r1 = sp.simplify((U1(T1, S2) - U1(S1, S2)) - (P(T1, S2) - P(S1, S2)))
r2 = sp.simplify((U2(S1, T2) - U2(S1, S2)) - (P(S1, T2) - P(S1, S2)))
print('  player 1 の残差 =', r1)
print('  player 2 の残差 =', r2)

print()
print('=== 2. 2 値・1 次元 (Case Two そのもの: Pa = softplus(-theta), Pb = softplus(theta) = Pa に負に相関) ===')
th0, s1, s2, t1, t2 = sp.symbols('th0 s1 s2 t1 t2', real=True)
sp_ = lambda x: sp.log(1 + sp.exp(x))
u1 = lambda a, b: sp_(-(th0 + a + b))
u2 = lambda a, b: sp_(th0 + a + b)
Pot = lambda a, b: u1(a, b) + b
e1 = sp.simplify(sp.expand_log((u1(t1, s2) - u1(s1, s2)) - (Pot(t1, s2) - Pot(s1, s2)), force=True))
e2 = sp.simplify(sp.expand_log((u2(s1, t2) - u2(s1, s2)) - (Pot(s1, t2) - Pot(s1, s2)), force=True))
print('  player 1 の残差 =', e1, ' / player 2 の残差 =', e2)
# 数でも確かめる
f1 = sp.lambdify((th0, s1, s2, t1), (u1(t1, s2) - u1(s1, s2)) - (Pot(t1, s2) - Pot(s1, s2)))
f2 = sp.lambdify((th0, s1, s2, t2), (u2(s1, t2) - u2(s1, s2)) - (Pot(s1, t2) - Pot(s1, s2)))
rng = np.random.default_rng(0)
m = 0.0
for _ in range(5000):
    a = rng.normal(0, 3, 4)
    m = max(m, abs(f1(*a)), abs(f2(*a)))
print('  5000 点での残差の最大 =', m)

print()
print('=== 3. Case Two (Pb = -Pa, Pa は狭義減少) の順序ポテンシャル P = s2 - s1 ===')
Pa = lambda t: np.log1p(np.exp(-t))
bad = 0
for _ in range(20000):
    a, b, c = rng.normal(0, 4, 3)
    # player 1 が s1 = a -> c
    dU = Pa(c + b) - Pa(a + b); dP = (b - c) - (b - a)
    bad += np.sign(dU) != np.sign(dP)
    # player 2 が s2 = b -> c
    dU = -Pa(a + c) + Pa(a + b); dP = (c - a) - (b - a)
    bad += np.sign(dU) != np.sign(dP)
print('  符号の不一致 =', bad, '/ 40000')

print()
print('=== 4. 対照: ロジットがパラメータの非線形 (2 層の積 g = w*v) なら改善の閉路があり、順序ポテンシャルも無い ===')
# X1 = X2, y1 != y2。U1 = softplus(-g), U2 = softplus(g)。player 1 は g を上げたい、player 2 は下げたい。
g = lambda th: th[0] * th[1]
# s1=(1,0), s1'=(1,2), s2=(0,-1), s2'=(-2,-1) で 4 点 a=(1,-1), b=(1,1), c=(-1,1), d=(-1,-1) (a+c = b+d)
s1, s1p, s2, s2p = np.array([1., 0.]), np.array([1., 2.]), np.array([0., -1.]), np.array([-2., -1.])
pts = [s1 + s2, s1p + s2, s1p + s2p, s1 + s2p]
print('  4 点 (a,b,c,d) =', [tuple(p) for p in pts], ' g =', [g(p) for p in pts])
u1v = lambda th: np.log1p(np.exp(-g(th)))
u2v = lambda th: np.log1p(np.exp(g(th)))
steps = [('p1', u1v, pts[0], pts[1]), ('p2', u2v, pts[1], pts[2]), ('p1', u1v, pts[2], pts[3]), ('p2', u2v, pts[3], pts[0])]
print('  改善の閉路か (各一方的な動きで自分の損失が下がる):', all(u(q) < u(p) for _, u, p, q in steps))

print()
print('=== 5. 同時の勾配のプレイは theta の上では U1+U2 の勾配降下になる (2 値の例, 周期は出ない) ===')
sig = lambda t: 1 / (1 + np.exp(-t))
for eta in (0.1, 1.0, 3.0):
    a, b = 2.0, 1.5
    for _ in range(2000):
        th = a + b
        ga, gb = -sig(-th), sig(th)  # dU1/ds1, dU2/ds2
        a, b = a - eta * ga, b - eta * gb
    print(f'  eta={eta}: 最後の theta = {a + b:.3e}')
# 4 の非ポテンシャルの例 (g = w*v) でも、同時の勾配のプレイは theta の上で U1+U2 の勾配降下
for eta in (0.1, 0.5):
    s1, s2 = np.array([1.0, 0.3]), np.array([0.5, 1.2])
    for _ in range(5000):
        th = s1 + s2
        grad_g = np.array([th[1], th[0]])
        s1 = s1 - eta * (-sig(-g(th))) * grad_g  # dU1/ds1 = -sigma(-g) grad g
        s2 = s2 - eta * sig(g(th)) * grad_g      # dU2/ds2 = sigma(g) grad g
    print(f'  g=w*v, eta={eta}: 最後の g = {g(s1 + s2):.3e}, U1+U2 = {u1v(s1 + s2) + u2v(s1 + s2):.6f} (最小は 2 log 2 = {2 * np.log(2):.6f})')
