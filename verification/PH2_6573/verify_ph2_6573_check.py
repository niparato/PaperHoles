# Theorem 1 と Theorem 2 の反例の数を出す (sympy で厳密な勾配、数値は float)
import sympy as sp

print('== Theorem 1: 対角 rho = diag(1,-1) の例 (証明が足した仮定も満たす) ==')
x = sp.symbols('x', real=True)
f1, f2 = x**2, x                     # f(x) = (x^2, x)
# 群 Z2 が R に x -> -x で働く (D_{g^-1} = -1、どの q ノルムも保つ)
# f(-x) = (x^2, -x) = diag(1,-1) f(x) を確かめる
assert sp.simplify(f1.subs(x, -x) - f1) == 0 and sp.simplify(f2.subs(x, -x) + f2) == 0
g12 = f1 - f2
dg = sp.diff(g12, x)
for x0 in (2, sp.Rational(3, 2)):
    fx = (f1.subs(x, x0), f2.subs(x, x0))
    fgx = (f1.subs(x, -x0), f2.subs(x, -x0))
    print(f' x={x0}: f(x)={fx} (予測 c=1), f(-x)={fgx} (予測 c=1)')
    print(f'   |grad g_12(x)| = {abs(dg.subs(x, x0))},  |grad g_12(-x)| = {abs(dg.subs(x, -x0))}')

print('== Theorem 1: 置換 rho (直交) で c が動かない例 ==')
y = sp.symbols('y1:4', real=True)
F = [yi**2 for yi in y]               # f_i(y) = y_i^2, 群は y1 と y2 の入れ替え、rho も同じ入れ替え
def grad(expr, pt):
    return [sp.diff(expr, v).subs(dict(zip(y, pt))) for v in y]
g31 = F[2] - F[0]
pt = (1, 2, 3)
gpt = (2, 1, 3)
print(' f(x)=', [Fi.subs(dict(zip(y, pt))) for Fi in F], ' f(gx)=', [Fi.subs(dict(zip(y, gpt))) for Fi in F], ' 予測はどちらも c=3')
for q in (1, 2, sp.oo):
    a = grad(g31, pt)
    b = grad(g31, gpt)
    na = sp.Matrix(a).norm(q)
    nb = sp.Matrix(b).norm(q)
    print(f'   q={q}: |grad g_31(x)|_q = {na},  |grad g_31(gx)|_q = {nb}')

print('== Theorem 2: SO(2) で不変 (rho = I、軌道平均と同じ) な滑らかな f(x) = sqrt(1+|x|^2) ==')
u, v = sp.symbols('u v', real=True)
f = sp.sqrt(1 + u**2 + v**2)
gf = sp.Matrix([sp.diff(f, u), sp.diff(f, v)])
def gat(pt):
    return gf.subs({u: pt[0], v: pt[1]}).evalf(30)
for r in (1, 3, 10):
    for h in (sp.Rational(1, 10), sp.Rational(1, 1000)):
        x0 = (r, 0)
        dG = (r, h)      # 軌道 (円) の接線の向き
        dP = (r + h, 0)  # 接線に直交 (半径の向き)
        on = (gat(dG) - gat(x0)).norm()
        off = (gat(dP) - gat(x0)).norm()
        print(f' r={r}, |delta|={float(h)}: on-orbit {float(on):.6g}, off-orbit {float(off):.6g}, on/off = {float(on/off):.4g} (1+r^2 = {1+r*r})')
# 有限の部分群 C4 (論文の P4) でも f は不変
for k in range(4):
    c, s = sp.cos(k*sp.pi/2), sp.sin(k*sp.pi/2)
    assert sp.simplify(f.subs({u: c*u - s*v, v: s*u + c*v}, simultaneous=True) - f) == 0
print(' f は C4 の回転でも不変 (確認済み)')
