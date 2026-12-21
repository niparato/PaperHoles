# PH2_6573 の反対尋問: Theorem 2 と Theorem 1 の反例を、前の台本を使わず sympy で厳密に出し直す
import sympy as sp

x1, x2, h, th = sp.symbols("x1 x2 h theta", real=True)
X = sp.Matrix([x1, x2])


def grad(f):
    return sp.Matrix([sp.diff(f, x1), sp.diff(f, x2)])


def rot(t):
    return sp.Matrix([[sp.cos(t), -sp.sin(t)], [sp.sin(t), sp.cos(t)]])


# ---- Theorem 2: SO(2) が R^2 に回転で働く。ρ = 1 (自明)。f は回転で不変 ----
cands = {
    "sqrt(1+|x|^2)": sp.sqrt(1 + x1**2 + x2**2),
    "log(1+|x|^2)": sp.log(1 + x1**2 + x2**2),
    # ノルムの非線形 (steerable CNN の norm nonlinearity) の後に 1 層: tanh(|x|^2/4)
    "tanh(|x|^2/4)": sp.tanh((x1**2 + x2**2) / 4),
}
for name, f in cands.items():
    # 不変の確認: f(R x) - f(x) = 0
    fr = f.subs({x1: sp.cos(th) * x1 - sp.sin(th) * x2, x2: sp.sin(th) * x1 + sp.cos(th) * x2}, simultaneous=True)
    inv = sp.simplify(fr - f)
    g = grad(f)
    print(f"== {name}  不変か: f(Rx)-f(x) = {inv}")
    for r in [1, 3, 10]:
        pt = {x1: r, x2: 0}
        g0 = g.subs(pt)
        H = sp.hessian(f, (x1, x2)).subs(pt)
        on1 = abs(sp.nsimplify(H[1, 1]))  # 接線 (0,1) の向きの 1 次の係数
        off1 = abs(sp.nsimplify(H[0, 0]))  # 半径 (1,0) の向き
        row = [f"r={r}: 1次の係数 on={sp.N(on1,4)} off={sp.N(off1,4)} on/off={sp.N(on1/off1,5) if off1!=0 else 'inf'}"]
        for hv in [sp.Rational(1, 1000), sp.Rational(1, 10)]:
            on = (g.subs({x1: r, x2: hv}) - g0).norm()
            off = (g.subs({x1: r + hv, x2: 0}) - g0).norm()
            # 証明の読み (x' が軌道の上): 弧の長さ hv だけ回した点
            ang = hv / r
            on_orb = (g.subs({x1: r * sp.cos(ang), x2: r * sp.sin(ang)}) - g0).norm()
            row.append(f"h={float(hv)}: on={sp.N(on,4)} on_orbit={sp.N(on_orb,4)} off={sp.N(off,4)} on/off={sp.N(on/off,4)}")
        print("  " + " | ".join(row))

# 一般の半径の関数 φ(r): 接線の向きの曲率 φ'(r)/r、半径の向き φ''(r)。Theorem 2 は |φ''| >> |φ'|/r を言う事になる
r = sp.symbols("r", positive=True)
phi = sp.sqrt(1 + r**2)
print("φ=sqrt(1+r^2): (φ'/r)/φ'' =", sp.simplify((sp.diff(phi, r) / r) / sp.diff(phi, r, 2)))

# 別の読み (直しの候補) の確かめ: 勾配のノルムの差 | ||∇f(x+δ)|| - ||∇f(x)|| |
f = cands["sqrt(1+|x|^2)"]
gn = grad(f).norm()
for rv in [1, 3]:
    for hv in [sp.Rational(1, 1000), sp.Rational(1, 100)]:
        on = abs(gn.subs({x1: rv, x2: hv}) - gn.subs({x1: rv, x2: 0}))
        off = abs(gn.subs({x1: rv + hv, x2: 0}) - gn.subs({x1: rv, x2: 0}))
        print(f"ノルムの差の読み r={rv} h={float(hv)}: on={sp.N(on,4)} off={sp.N(off,4)}")

# Definition 13 / 式 (4) の軌道平均の勾配 (1/|G|)Σ∇f(g·x) は、SO(2) と ρ=1 では回した勾配の平均で 0
print("SO(2) の回転行列の Haar 平均:", sp.simplify(sp.integrate(rot(th), (th, 0, 2 * sp.pi)) / (2 * sp.pi)))
print("C4 の回転行列の平均:", sum((rot(k * sp.pi / 2) for k in range(4)), sp.zeros(2)) / 4)

# ---- Theorem 1 ----
x = sp.symbols("x", real=True)
# 例 1: Z2 が R に x -> -x、ρ = diag(1,-1)、f = (x^2, x)
F = sp.Matrix([x**2, x])
rho = sp.diag(1, -1)
print("例1 同変か:", sp.simplify(F.subs(x, -x) - rho * F).T)
gm = F[0] - F[1]
for xv in [2, sp.Rational(3, 2)]:
    print(f"例1 x={xv}: f(x)={list(F.subs(x,xv))} f(-x)={list(F.subs(x,-xv))}  |g'(x)|={abs(sp.diff(gm,x).subs(x,xv))} |g'(-x)|={abs(sp.diff(gm,x).subs(x,-xv))}")

# 例 2: R^3 で y1 と y2 を入れ替える Z2、ρ も同じ置換、f_i = y_i^2
y = sp.symbols("y1:4", real=True)
P = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 1]])
Fy = sp.Matrix([yi**2 for yi in y])
Y = sp.Matrix(y)
print("例2 同変か:", sp.simplify(Fy.subs(dict(zip(y, P * Y)), simultaneous=True) - P * Fy).T)
g31 = Fy[2] - Fy[0]
gr = sp.Matrix([sp.diff(g31, v) for v in y])
p0 = dict(zip(y, [1, 2, 3]))
p1 = dict(zip(y, [2, 1, 3]))
print("例2 予測:", list(Fy.subs(p0)), list(Fy.subs(p1)))
for q in [1, 2, sp.oo]:
    print(f"例2 q={q}: ||∇g31(y)||={gr.subs(p0).norm(q)}  ||∇g31(g·y)||={gr.subs(p1).norm(q)}")
# Lemma 2 の右辺 ρ33 f3 - ρ11 f1 と左辺 g31(g·y)
print("Lemma 2 左辺:", sp.expand(g31.subs(dict(zip(y, P * Y)), simultaneous=True)), " 右辺:", P[2, 2] * Fy[2] - P[0, 0] * Fy[0])
