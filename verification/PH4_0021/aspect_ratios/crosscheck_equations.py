"""PH4_0021: verify_ph4_0021.py とは別に書いた検算 (sympy・mpmath)。

1. 係数を Price の公式 (共分散を導関数の期待値で展開する) で出し直す。
   証明の第 3 節は Wick の対の数え方で出しているので、別の道筋になる。
2. 証明の第 6 節の多項式の係数と、下からの評価を sympy で確かめる。
3. 実際の極限の連立式 (B) と論文の式 (15)-(19) を二分法で解き、
   表の値 (mpmath 40 桁) と、全域での 1/q - 1/q0 > 7/16 (float の格子) を確かめる。
"""
from fractions import Fraction as Fr

import mpmath as mp
import sympy as sp

y, zz = sp.symbols("y z")
sig = y**3 + y**2 - 1


def mu(k, h):
    """E[sigma^(k)(sqrt(h) Z)], Z ~ N(0,1)."""
    poly = sp.Poly(sp.expand(sp.diff(sig, y, k).subs(y, sp.sqrt(h) * zz)), zz)
    return sp.nsimplify(sum(cf * (0 if deg % 2 else sp.factorial2(deg - 1)) for (deg,), cf in poly.terms()))


def cov_parts(l, h):
    """分散 h・共分散 l*T_ij の Gaussian 対に sigma を掛けた共分散の、T の係数と等方の係数 (d が大きい極限)。"""
    lin = l * mu(1, h) ** 2
    iso = sum(l**k / sp.factorial(k) * mu(k, h) ** 2 for k in range(2, 4))  # sigma は 3 次
    return sp.nsimplify(lin), sp.nsimplify(iso)


half = sp.Rational(1, 2)
a, v = cov_parts(half, 1)  # 論文: 全部の標本で g = 1/2, h = 1
tT, tI = cov_parts(1, 1)
b, c0 = tT - a, tI - v
print("paper a, b, v, c0 =", a, b, v, c0)
assert (a, b, v, c0) == (sp.Rational(9, 2), sp.Rational(9, 2), sp.Rational(5, 4), sp.Rational(27, 4))

comps = [(sp.Rational(2, 3), sp.Rational(1, 4)), (sp.Rational(1, 3), sp.Integer(1))]  # (確率, g = S/2)
beta = cc = 0
ai, vi = [], []
for pi_, g in comps:
    h = g + half
    dT, dI = cov_parts(g, h)
    fT, fI = cov_parts(h, h)
    ai.append(dT)
    vi.append(dI)
    beta += pi_ * (fT - dT)
    cc += pi_ * (fI - dI)
print("actual beta, c =", beta, cc, " a_i =", ai, " v_i =", vi)
assert (beta, cc) == (sp.Rational(81, 16), sp.Rational(63, 8))
assert ai == [sp.Rational(81, 64), sp.Rational(81, 4)] and vi == [sp.Rational(7, 32), 8]

# 2. 第 6 節の多項式
x, Y = sp.symbols("x Y", positive=True)
L0 = a * x + v
Ls = [ai[0] * x + vi[0], ai[1] * x + vi[1]]
pis = [pc[0] for pc in comps]
expr = (cc - c0) + (beta - b) * x + sum(p_ * Li / (1 + Y * Li) for p_, Li in zip(pis, Ls)) - L0 / (1 + Y * L0) - sp.Rational(7, 16)
poly = sp.Poly(sp.cancel(sp.together(expr * (1 + Y * L0) * (1 + Y * Ls[0]) * (1 + Y * Ls[1]))), Y)
coef = {k: sp.expand(poly.coeff_monomial(Y**k)) for k in range(4)}
claimed = {
    0: sp.Rational(9, 4) + sp.Rational(117, 32) * x,
    1: (1538 - 4059 * x - 22923 * x**2) / sp.Integer(1024),
    2: (33858 + 248571 * x + 525528 * x**2 + 282123 * x**3) / sp.Integer(4096),
    3: sp.expand((11 + 9 * x) * L0 * Ls[0] * Ls[1] / 16),
}
for k in range(4):
    assert sp.expand(coef[k] - claimed[k]) == 0, (k, coef[k])
lower = sp.expand((1 + x) * (2 - 23 * x * Y + 68 * x**2 * Y**2))
for k in range(3):
    d_ = sp.Poly(sp.expand(coef[k] - lower.coeff(Y, k)), x)
    assert all(cf >= 0 for cf in d_.coeffs()), (k, d_)
assert 23**2 < 4 * 2 * 68
print("PASS: section 6 polynomial coefficients and the lower bound (1+x)(2-23xy+68x^2y^2)")

q0min = sp.Rational(1, 18)
assert a + b + v + c0 == 17
assert sp.Rational(7, 16) * q0min**2 / (1 + sp.Rational(7, 16) * q0min) == sp.Rational(7, 5310)
print("PASS: q0 >= 1/18 gives q0 - q > 7/5310 at w = 1")

# 3. 二つの連立式を解く
FR = {k: Fr(int(sp.Rational(val).p), int(sp.Rational(val).q)) for k, val in
      dict(a=a, b=b, v=v, c0=c0, beta=beta, c=cc, a1=ai[0], a2=ai[1], v1=vi[0], v2=vi[1]).items()}
FR.update(p1=Fr(2, 3), p2=Fr(1, 3))


def consts(T):
    return {k: T(f.numerator) / T(f.denominator) for k, f in FR.items()}


def bisect(f, lo, hi, it):
    flo = f(lo)
    for _ in range(it):
        mid = (lo + hi) / 2
        fm = f(mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return (lo + hi) / 2


def actual_q(P, N, w, K, it):
    gam = P / N

    def VB(q, u):
        D1 = 1 + gam * (K["a1"] * u + K["v1"] * q)
        D2 = 1 + gam * (K["a2"] * u + K["v2"] * q)
        V = w + K["c"] + K["p1"] * K["v1"] / D1 + K["p2"] * K["v2"] / D2
        B = K["beta"] + K["p1"] * K["a1"] / D1 + K["p2"] * K["a2"] / D2
        return V, B

    def u_of(q):
        return bisect(lambda u: u * (1 + P * q * VB(q, u)[1]) - q, 0 * q, q, it)

    def H(q):
        u = u_of(q)
        V, B = VB(q, u)
        return q * V + u * B - 1

    q = bisect(H, 1 / (w + K["c"]) * 1e-12, 1 / (w + K["c"]), it)
    return q, u_of(q)


def paper_q(P, N, w, K, it):
    gam = P / N
    A, Bb, Vv, C0 = K["a"], K["b"], K["v"], K["c0"]

    def r_of(q):
        return bisect(lambda r: r / q + P * r * (Bb + A / (1 + gam * (A * r + Vv * q))) - 1, 0 * q, q, it)

    def H0(q):
        r = r_of(q)
        return (w + C0) * q + Bb * r + (A * r + Vv * q) / (1 + gam * (A * r + Vv * q)) - 1

    q = bisect(H0, 1 / (w + C0) * 1e-12, 1 / (w + C0), it)
    r = r_of(q)
    res19 = P * (C0 + w) + P * Vv / (1 + gam * (A * r + Vv * q)) + (1 - P) / q - r / q**2  # 式 (19)、s = r
    return q, r, res19


mp.mp.dps = 40
KM = consts(mp.mpf)
w = mp.mpf(1)
for P, N in [(1, 1), (8, 64), (64, 8), (64, mp.mpf(64640) / 1917), (64, 64), (64, 4096)]:
    P, N = mp.mpf(P), mp.mpf(N)
    q, u = actual_q(P, N, w, KM, 150)
    q0, r0, res = paper_q(P, N, w, KM, 150)
    print(f"P={mp.nstr(P, 4):>4} N={mp.nstr(N, 10):>12}  q={mp.nstr(q, 11)}  q0={mp.nstr(q0, 11)}  "
          f"1/q-1/q0={mp.nstr(1 / q - 1 / q0, 6)}  eq19 residual={mp.nstr(res, 2)}")
    assert abs(res) < mp.mpf(10) ** -25

KF = consts(float)
worst = None
grid = [10 ** (e / 4) for e in range(-12, 17)]
for P in grid:
    for N in grid:
        q, _ = actual_q(P, N, 1.0, KF, 80)
        q0, _, _ = paper_q(P, N, 1.0, KF, 80)
        g_ = 1 / q - 1 / q0
        if worst is None or g_ < worst[0]:
            worst = (g_, P, N, q0 - q)
print(f"grid P,N in 1e-3..1e4 (29x29): min 1/q-1/q0 = {worst[0]:.6f} at P={worst[1]:.4g} N={worst[2]:.4g} (q0-q={worst[3]:.6g})")
assert worst[0] > 7 / 16 and worst[3] > 7 / 5310
print("PASS: 1/q - 1/q0 > 7/16 and q0 - q > 7/5310 on the whole grid")
