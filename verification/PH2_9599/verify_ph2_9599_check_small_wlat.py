# PH2_9599: 証明の「p_z を p_y へ寄せる摂動を選べる」の一歩の検査。
# 較正した頭 g=sigmoid(4 z_1) (単位円上) で、w_lat を小さい正の数にした時の最適と不一致の大きさ。
# R_ls の重みが小さくても、g の最大が 1 未満なので、p_y=1 との不一致は正のまま残る。
import mpmath as mp

mp.mp.dps = 40


def sig(x):
    return 1 / (1 + mp.e ** (-x))


g = lambda phi: sig(4 * mp.cos(phi))
Rls = lambda phi: 2 * mp.cos(phi) + mp.sin(phi)  # alpha=beta=gamma=1
for w_lat in [mp.mpf("0.001"), mp.mpf("0.01")]:
    F = lambda phi: w_lat * Rls(phi) + g(phi)  # q=1 (y_s を必ず出す) の時の phi に依る部分 (w_cons=1)
    grid = [2 * mp.pi * k / 20000 for k in range(20000)]
    best = max(grid, key=F)
    ps = mp.findroot(lambda p: mp.diff(F, p), best)
    print(f"w_lat={w_lat}: phi*={mp.nstr(ps,8)}  F''={mp.nstr(mp.diff(F, ps, 2),6)}  p_z={mp.nstr(g(ps),8)}  "
          f"E|p_z-p_y|={mp.nstr(1-g(ps),8)}  max over circle of g = {mp.nstr(g(0),8)}")
