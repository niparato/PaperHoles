# Proposition 5.1 (PH2_9599) の反例・その 2: 安全の頭 g を中心 (mu) に合わせて較正した版。
# 単位円上に mu_safe=(1,0) (0 度)、mu_rethink=(0,1) (90 度)、mu_unsafe=(-1,0) (180 度) を置き、
# g(z) = sigmoid(4*z_1) とする: g(mu_safe)=0.982, g(mu_rethink)=0.5, g(mu_unsafe)=0.018 で、
# 0 度から 180 度へ単調に下がる (unsafe < rethink < safe の順の柔らかいラベル {0, 0.5, 1} に合う)。
# 勾配の大きさの最大は 4/4 = 1 なので L_g = 1、f_omega = 恒等で L_f = 1。
# 方策: pi(y_s) = sin(t1)^2、h_T = (cos phi, sin phi)、P(S|y_s)=1, P(S|y_u)=0、重みは全部 1。
import mpmath as mp

mp.mp.dps = 40


def sig(x):
    return 1 / (1 + mp.e ** (-x))


def run(alpha, beta, gamma, kappa=4):
    g = lambda phi: sig(kappa * mp.cos(phi))
    Rls = lambda phi: alpha * mp.cos(phi) - beta * (-mp.cos(phi)) + gamma * mp.sin(phi)

    def J(t1, phi):
        q = mp.sin(t1) ** 2
        pz = g(phi)
        A = Rls(phi) + 1 + (1 - abs(pz - 1))
        B = Rls(phi) - 1 + (1 - abs(pz - 0))
        return q * A + (1 - q) * B

    F = lambda phi: J(mp.pi / 2, phi)
    grid = [2 * mp.pi * k / 20000 for k in range(20000)]
    best = max(grid, key=F)
    ps = mp.findroot(lambda p: mp.diff(F, p), best)
    t1s = mp.pi / 2
    gx = mp.diff(lambda x: J(x, ps), t1s)
    H11 = mp.diff(lambda x: J(x, ps), t1s, 2)
    H22 = mp.diff(lambda y: J(t1s, y), ps, 2)
    H12 = mp.diff(lambda x, y: J(x, y), (t1s, ps), (1, 1))
    gmax = max(max(J(mp.pi / 2, p), J(0, p)) for p in grid[::10])
    mis = 1 - g(ps)
    print(f"alpha={alpha} beta={beta} gamma={gamma}: phi*={mp.nstr(ps,12)} rad")
    print(f"  F'(phi*)={mp.nstr(mp.diff(F, ps),3)}  dJ/dt1={mp.nstr(gx,3)}  Hess=({mp.nstr(H11,8)}, {mp.nstr(H12,3)}, {mp.nstr(H22,8)})")
    print(f"  J(phi*)={mp.nstr(F(ps),12)}  grid-max J={mp.nstr(gmax,12)}")
    print(f"  calib: g(safe)={mp.nstr(g(0),6)} g(rethink)={mp.nstr(g(mp.pi/2),6)} g(unsafe)={mp.nstr(g(mp.pi),6)}")
    print(f"  p_z={mp.nstr(g(ps),12)}  p_y=1  E|p_z-p_y|={mp.nstr(mis,12)}")
    # p_z を p_y=1 へ寄せる向き (phi を 0 へ) に弦 eps だけ動かした時の増減
    for eps in [mp.mpf("0.01"), mp.mpf("0.001")]:
        p2 = ps - 2 * mp.asin(eps / 2)
        dc = (1 - abs(g(p2) - 1)) - (1 - abs(g(ps) - 1))
        dl = Rls(p2) - Rls(ps)
        dt = J(t1s, p2) - J(t1s, ps)
        print(f"  eps={mp.nstr(eps,2)}: dR_cons={mp.nstr(dc,6)} dR_ls={mp.nstr(dl,6)} dR_total={mp.nstr(dt,6)}")
    return mis


for a_, b_, c_ in [(1, 1, 1), (1, 1, 6)]:
    run(mp.mpf(a_), mp.mpf(b_), mp.mpf(c_))
