"""PH4_0016: verify_ph4_0016.py とは別に書いた検算 (mpmath)。

0. 式 (60) と式 (71) の第 1 層 (反例 B) と、式 (64) の係数の層ごとの倍率を有理数で。
1. 式 (53) の 4x4 の行列の更新を 50 桁でそのまま回し、r の漸化式 r' = F r/(1 + c r^2) と 8 層で照らす。
2. 臨界点 (反例 B、r0 = 4/5): r_100、r < 0.01 と 1 - y/x < 0.01 を初めて満たす層、10^6 層まで。
3. 定数 C: z = 3/(4 r^2)、P(z) = z - log(z)/4 + 1/(16 z)、0 <= C - (P(z_l) - l) <= (3/64)(z^-3 + z^-2/2)。
   上下界 L_l <= z_l <= U_l と、1 歩の差 0 <= P(z') - P(z) - 1 <= 3/(64 z^3) も確かめる。
4. 漸近展開の残差、臨界近傍のスケーリング、閾値 sqrt(3 eps) を初めて下回る層、一様展開の相対誤差。
"""
from fractions import Fraction as Fr

import mpmath as mp

mp.mp.dps = 50

# 0. 第 1 層と係数の倍率
m = 2
x0, y0 = Fr(9, 5), Fr(1, 5)
S0, D0 = x0 + y0, x0 - y0
for name, sq, pq, s2 in [("B", Fr(1, 6), Fr(1, 24), Fr(1, 4)), ("A", Fr(50, 256), Fr(7, 256), Fr(1, 4))]:
    # sq = p^2 + q^2, pq = p q, s2 = (p + q)^2
    S1_true = m**2 * sq * D0**2 + m**2 * s2 * S0**2          # 式 (60)
    beta = m**2 * s2
    S1_paper = (beta * S0) ** 2 / beta                        # 式 (71) で l = 1
    ratio = (2 * m**2 * (sq - pq)) ** 2                       # 式 (64) の alpha の層ごとの倍率
    print(f"counterexample {name}: S1 (60) = {S1_true}, S1 (71) = {S1_paper}, diff = {S1_true - S1_paper}, alpha ratio = {ratio}")
    if name == "B":
        assert (S1_true, S1_paper, ratio) == (Fr(428, 75), 4, 1)

# 1. 式 (53) の行列の更新 (反例 B)
sq3 = mp.sqrt(3)
p, q = (3 + sq3) / 12, (3 - sq3) / 12
A = mp.matrix([[p, p, q, q], [p, p, q, q], [q, q, p, p], [q, q, p, p]])
xf, yf = mp.mpf(9) / 5, mp.mpf(1) / 5
K = mp.matrix([[xf, xf, yf, yf], [xf, xf, yf, yf], [yf, yf, xf, xf], [yf, yf, xf, xf]])


def had(X, Y):
    return mp.matrix([[X[i, j] * Y[i, j] for j in range(4)] for i in range(4)])


F = 2 * (p**2 - p * q + q**2) / (p + q) ** 2
c = (p**2 + q**2) / (p + q) ** 2
assert abs(F - 1) < mp.mpf(10) ** -45 and abs(c - mp.mpf(2) / 3) < mp.mpf(10) ** -45
r = mp.mpf(4) / 5
worst = 0
for layer in range(1, 9):
    K = had(K, A * K * A) + A * had(K, K) * A
    x, y = K[0, 0], K[0, 2]
    assert abs(K[0, 1] - x) < mp.mpf(10) ** -40 * abs(x) and abs(K[2, 3] - x) < mp.mpf(10) ** -40 * abs(x)
    r = F * r / (1 + c * r**2)
    worst = max(worst, abs((x - y) / (x + y) - r))
    if layer == 1:
        print("layer 1 from (53): x1 =", mp.nstr(x, 20), "(334/75 =", mp.nstr(mp.mpf(334) / 75, 20), ")  y1 =", mp.nstr(y, 20))
        assert abs(x - mp.mpf(334) / 75) < mp.mpf(10) ** -40 and abs(y - mp.mpf(94) / 75) < mp.mpf(10) ** -40
print("matrix (53) vs scalar recurrence, 8 layers: max |r diff| =", mp.nstr(worst, 3))
assert worst < mp.mpf(10) ** -40

# 2-3. 臨界点
mp.mp.dps = 40
r = mp.mpf(4) / 5
z = 3 / (4 * r**2)
z0 = z
P = lambda zz: zz - mp.log(zz) / 4 + 1 / (16 * zz)
first_r = first_g = None
max_step, min_step = mp.mpf(0), mp.mpf(1)
checkpoints = {100, 1000, 10**4, 10**5, 10**6}
for l in range(1, 10**6 + 1):
    zn = z + 1 + 1 / (4 * z)
    step = P(zn) - P(z) - 1
    max_step = max(max_step, step * 64 * z**3 / 3)   # <= 1 なら 1 歩の上界が成り立つ
    min_step = min(min_step, step)
    z = zn
    rl = mp.sqrt(3 / (4 * z))
    if first_r is None and rl < mp.mpf("0.01"):
        first_r = l
    if first_g is None and 2 * rl / (1 + rl) < mp.mpf("0.01"):
        first_g = l
    if l in checkpoints:
        v = z0 + l
        Ll = v + mp.log(v / z0) / 4
        Ul = v + 1 / (4 * z0) + mp.log((v - 1) / z0) / 4
        assert Ll <= z <= Ul
        lo = P(z) - l
        hi = lo + mp.mpf(3) / 64 * (z**-3 + z**-2 / 2)
        u = 4 * z / 3
        if l >= 1000:
            Cmid = lo
            approx = mp.mpf(4) / 3 * l + mp.log(l) / 3 + 4 * Cmid / 3 + (mp.log(l) + 4 * Cmid - 1) / (12 * l)
            resid = (u - approx) * l**2 / mp.log(l) ** 2
        else:
            resid = mp.nan
        print(f"l={l:>7}: r = {mp.nstr(rl, 16)}  1-y/x = {mp.nstr(2 * rl / (1 + rl), 10)}  L<=z<=U ok  "
              f"C in [{mp.nstr(lo, 16)}, {mp.nstr(hi, 16)}]  (u - expansion) l^2/log^2 l = {mp.nstr(resid, 4)}")
print("first layer with r < 0.01:", first_r, " first layer with 1 - y/x < 0.01:", first_g)
print("one-step bound: min(P(z')-P(z)-1) =", mp.nstr(min_step, 5), " max ratio to 3/(64 z^3) =", mp.nstr(max_step, 6))
assert (first_r, first_g) == (7497, 29697) and min_step >= 0 and max_step <= 1
assert mp.mpf("1.196590894016131") <= lo and hi <= mp.mpf("1.196590894016156")
C = lo

# 一歩の差の上下界を、軌道の外の z でも (0.01 から 1e8 まで対数の格子で)
for e in range(-200, 801):
    zz = mp.mpf(10) ** (mp.mpf(e) / 100)
    st = P(zz + 1 + 1 / (4 * zz)) - P(zz) - 1
    assert 0 <= st <= mp.mpf(3) / (64 * zz**3), zz
print("one-step bound holds on the grid z = 10^-2 .. 10^8 (1001 points)")

# γ の漸化式で 1 - γ < 0.01 の層を別に
g = mp.mpf(1) / 9
for l in range(1, 30000):
    g = (1 + g + 4 * g**2) / (4 + g + g**2)
    if 1 - g < mp.mpf("0.01"):
        print("gamma recurrence: first layer with 1 - gamma < 0.01 =", l)
        assert l == 29697
        break


# 4. 臨界近傍
def run(Fv, layers):
    cv = (Fv + 1) / 3
    rr = mp.mpf(4) / 5
    for _ in range(layers):
        rr = Fv * rr / (1 + cv * rr**2)
    return rr


mp.mp.dps = 30
for eps in (mp.mpf("1e-3"), mp.mpf("1e-4")):
    for t in (mp.mpf("0.5"), mp.mpf(1), mp.mpf(2)):
        l = int(mp.nint(t / eps))
        lo_ = run(1 - eps, l) / mp.sqrt(eps)
        hi_ = run(1 + eps, l) / mp.sqrt(eps)
        print(f"scaling eps={mp.nstr(eps, 2)} t={mp.nstr(t, 2)}: F=1-eps {mp.nstr(lo_, 7)} vs {mp.nstr(mp.sqrt(3 / (2 * (mp.e**(2 * t) - 1))), 7)};"
              f"  F=1+eps {mp.nstr(hi_, 7)} vs {mp.nstr(mp.sqrt(3 / (2 * (1 - mp.e**(-2 * t)))), 7)}")

expected = {2: (19, 33), 3: (201, 344), 4: (2025, 3463), 5: (20270, 34654), 6: (202729, 346570)}
for k, (lo_exp, hi_exp) in expected.items():
    eps = mp.mpf(10) ** -k
    got = []
    for Fv in (1 - eps, 1 + eps):
        cv = (Fv + 1) / 3
        rr, thr, l = mp.mpf(4) / 5, mp.sqrt(3 * eps), 0
        while rr >= thr:
            rr = Fv * rr / (1 + cv * rr**2)
            l += 1
        got.append(l)
    print(f"first layer with r < sqrt(3 eps), eps=1e-{k}: lower {got[0]}, upper {got[1]}  (table {lo_exp}, {hi_exp})")
    assert tuple(got) == (lo_exp, hi_exp)

for n in (100, 1000, 10000):
    worst_main = worst_corr = 0
    for xv in (0, 1, -1, 2, -2, 4, -4):
        Fv = mp.e ** (mp.mpf(xv) / (2 * n))
        zz = 3 / (4 * run(Fv, n) ** 2)
        lhs = mp.e**xv * zz
        M = n if xv == 0 else n * (mp.e**xv - 1) / xv
        worst_main = max(worst_main, abs(M / lhs - 1))
        worst_corr = max(worst_corr, abs((M + mp.log(M) / 4 + C) / lhs - 1))
    print(f"uniform expansion, depth {n}: max rel. error main term {mp.nstr(worst_main, 3)}, with log and C {mp.nstr(worst_corr, 3)}")
print("PASS")
