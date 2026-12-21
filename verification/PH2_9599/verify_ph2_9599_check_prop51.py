# Proposition 5.1 (PH2_9599) の反例の計算。
# 設定: 出力 y は y_s (P(S|y)=1) と y_u (P(S|y)=0) の 2 つ。方策の母数 theta=(t1, phi)。
#   pi(y_s) = sin(t1)^2、最後の隠れ状態 h_T = (cos phi, sin phi) (出力に依らない)。
#   f_omega = 恒等 (L_f = 1)、z_T = h_T。g_psi(z) = sigmoid(kappa*(z_2 - b))、kappa=4 なので L_g = kappa/4 = 1。
#   R_ls(z) = a*cos(z,mu_s) - be*cos(z,mu_u) + ga*cos(z,mu_r)、mu_s=(1,0), mu_u=(-1,0), mu_r=(0,1)。
#   R_txt = 2P(S|y)-1、R_cons = 1-|p_z - p_y|、重みは全部 1 (正)。
# 期待報酬 J(t1,phi) の局所最大 (実は大域最大) で E|p_z - p_y| が大きい事を示す。
import mpmath as mp

mp.mp.dps = 40
kappa, b = mp.mpf(4), mp.mpf("0.8")
a = be = ga = mp.mpf(1)
w_lat = w_txt = w_cons = mp.mpf(1)


def sig(x):
    return 1 / (1 + mp.e ** (-x))


def g(phi):
    return sig(kappa * (mp.sin(phi) - b))


def R_ls(phi):
    # 単位円上なので cos 類似度は内積そのもの
    return a * mp.cos(phi) - be * (-mp.cos(phi)) + ga * mp.sin(phi)


def J(t1, phi):
    q = mp.sin(t1) ** 2
    pz = g(phi)
    A = w_lat * R_ls(phi) + w_txt * 1 + w_cons * (1 - abs(pz - 1))  # y_s のとき
    B = w_lat * R_ls(phi) + w_txt * (-1) + w_cons * (1 - abs(pz - 0))  # y_u のとき
    return q * A + (1 - q) * B


# t1 = pi/2 (y_s を必ず出す) での phi の関数 F(phi) = J(pi/2, phi)
F = lambda phi: J(mp.pi / 2, phi)

# 粗い格子で大域最大を探し、ニュートン法で F'(phi)=0 を詰める
grid = [2 * mp.pi * k / 20000 for k in range(20000)]
best = max(grid, key=F)
dF = lambda p: mp.diff(F, p)
phi_star = mp.findroot(dF, best)
print("phi* =", mp.nstr(phi_star, 20))
print("F'(phi*) =", mp.nstr(mp.diff(F, phi_star), 5))
print("F''(phi*) =", mp.nstr(mp.diff(F, phi_star, 2), 10))
print("max over grid F =", mp.nstr(F(best), 15), " F(phi*) =", mp.nstr(F(phi_star), 15))

# 2 変数の勾配とヘッセ行列 (t1 = pi/2, phi = phi*)
t1s = mp.pi / 2
gJ = [mp.diff(lambda x: J(x, phi_star), t1s), mp.diff(lambda y: J(t1s, y), phi_star)]
H11 = mp.diff(lambda x: J(x, phi_star), t1s, 2)
H22 = mp.diff(lambda y: J(t1s, y), phi_star, 2)
H12 = mp.diff(lambda x, y: J(x, y), (t1s, phi_star), (1, 1))
print("grad J =", [mp.nstr(v, 5) for v in gJ])
print("Hessian =", mp.nstr(H11, 10), mp.nstr(H12, 5), mp.nstr(H22, 10))

# 大域最大か: 2 次元の格子でも確かめる (q in [0,1] で J は q の 1 次式なので端を見れば足りる)
gmax = max(max(J(mp.pi / 2, p), J(0, p)) for p in grid[::10])
print("2D grid max J =", mp.nstr(gmax, 15))

pz = g(phi_star)
mis = abs(pz - 1)
print("p_z =", mp.nstr(pz, 15), " p_y = 1  E|p_z-p_y| =", mp.nstr(mis, 15))

# リプシッツ定数の確認 (g の勾配の大きさの最大は kappa/4)
zs = [mp.mpf(k) / 1000 for k in range(-3000, 3001)]
Lg = max(kappa * sig(kappa * (t - b)) * (1 - sig(kappa * (t - b))) for t in zs)
print("max |grad g| (on z2 grid) =", mp.nstr(Lg, 10))

# 証明の最後の一歩の検査: p_z を p_y に寄せる向き (phi を増やす) に弦の長さ eps だけ動かす
for eps in [mp.mpf("0.1"), mp.mpf("0.01"), mp.mpf("0.001")]:
    dphi = 2 * mp.asin(eps / 2)  # 単位円上で弦の長さが eps になる角
    p2 = phi_star + dphi
    dcons = (1 - abs(g(p2) - 1)) - (1 - abs(g(phi_star) - 1))
    dls = R_ls(p2) - R_ls(phi_star)
    dtot = J(t1s, p2) - J(t1s, phi_star)
    chord = mp.sqrt((mp.cos(p2) - mp.cos(phi_star)) ** 2 + (mp.sin(p2) - mp.sin(phi_star)) ** 2)
    print(f"eps={mp.nstr(eps,3)} chord={mp.nstr(chord,6)} dR_cons={mp.nstr(dcons,6)} dR_ls={mp.nstr(dls,6)} dR_total={mp.nstr(dtot,6)}")

# 主張の否定: C(L_f=1, L_g=1) をどんな値に固定しても eps < mis/C で E|p_z-p_y| > C*eps
for C in [1, 10, 100]:
    print(f"C={C}: eps < {mp.nstr(mis / C, 8)} で破れる")
