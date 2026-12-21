# 反対尋問: Theorem 5.4 (CFO の最適性) を、Alg.1 の Eq.8 (罰則を標本ごとの c(x) に掛ける) どおりに
# 厳密な解法 (eps_k = 0) で回して確かめる。抽象的な分布の最適化だけ。
# (A) 2 点の分布 (分数の近くまで mpmath の 50 桁)  (B) 連続: q = N(0,1), c(x) = 1 + x (線形), B = 1
# どちらも r = 0 (論文の Eq.6 の「制約つき生成」)、q 自身が境界で実行可能なので大域最大は p = q (F = 0)。
import mpmath as mp

mp.mp.dps = 50
hinge2 = lambda t: max(mp.mpf(0), t) ** 2


def run_discrete(q, c, r, B, alpha, rho_init, eta, tau, lam_min, K=12):
    """Alg.1 を厳密に回す。Step 2 は Gibbs の厳密解 p ∝ q exp(f/alpha) (Eq.13 の argmax、eps_k = 0)。"""
    lam, rho, Vprev = mp.mpf(0), mp.mpf(rho_init), None
    rows = []
    for k in range(1, K + 1):
        f = [r[i] - rho / 2 * hinge2(c[i] - B - lam / rho) for i in range(len(q))]  # Eq.8
        w = [q[i] * mp.e ** (f[i] / alpha) for i in range(len(q))]
        Z = sum(w)
        p = [wi / Z for wi in w]  # Eq.9 / Eq.13
        G = sum(p[i] * c[i] for i in range(len(q))) - B  # Eq.10
        V = min(G, -lam / rho)
        rows.append((k, p, G, lam, rho, V))
        lam_next = max(lam_min, min(mp.mpf(0), lam - rho * G))  # Eq.11
        if k == 1 or V <= tau * Vprev:  # Eq.12
            rho_next = rho
        else:
            rho_next = eta * rho
        lam, rho, Vprev = lam_next, rho_next, V
    return rows


def kl(p, q):
    return sum(pi * mp.log(pi / qi) for pi, qi in zip(p, q) if pi > 0)


print("(A) X={a,b}, q=(1/2,1/2), r=0, c=(0,2), B=1, alpha=1, rho_init=2, eta=2, tau=0.5, lam_min=-10")
q = [mp.mpf(1) / 2, mp.mpf(1) / 2]
c = [mp.mpf(0), mp.mpf(2)]
r = [mp.mpf(0), mp.mpf(0)]
rows = run_discrete(q, c, r, mp.mpf(1), mp.mpf(1), 2, 2, mp.mpf("0.5"), -10)
for k, p, G, lam, rho, V in rows[:4] + rows[-1:]:
    print(f"  k={k:2d} p(b)={mp.nstr(p[1], 12)} G={mp.nstr(G, 12)} lam={mp.nstr(lam, 6)} rho={mp.nstr(rho, 6)} V={mp.nstr(V, 12)}")
pbar = rows[-1][1]
F_bar = -kl(pbar, q)
print("  極限 p(b) の閉じた形 e^-1/(1+e^-1) =", mp.nstr(mp.e ** -1 / (1 + mp.e ** -1), 12))
print("  <G(pbar)>_+ =", mp.nstr(max(0, rows[-1][2]), 6), " (実行可能)")
print("  F(pbar) = -KL(pbar||q) =", mp.nstr(F_bar, 12), "  F(q) = 0 で q は実行可能 (E_q[c] = 1 = B)")
# Assumption 5.1 (点ごとの f_k) が eps=0 で成り立つ事: 目的 E_p[f]-KL を p(b) の格子と黄金分割で最大化
f1 = [mp.mpf(0), mp.mpf(-1)]
obj = lambda t: (1 - t) * f1[0] + t * f1[1] - kl([1 - t, t], q)
tbest = mp.findroot(lambda t: mp.diff(obj, t), mp.mpf("0.27"))
print("  Eq.13 の目的の停留点 p(b) =", mp.nstr(tbest, 15), " = p_1(b) との差", mp.nstr(abs(tbest - rows[0][1][1]), 3))
# 付録 Eq.24 (期待値への罰則) の L との食い違い
rho1 = mp.mpf(2)
L24 = lambda t: -kl([1 - t, t], q) - rho1 / 2 * hinge2(2 * t - 1)
print("  付録 Eq.24 の L: L(p_1) =", mp.nstr(L24(rows[0][1][1]), 12), " L(q) =", mp.nstr(L24(mp.mpf(1) / 2), 12),
      " → p_1 は E.1 を eps < ", mp.nstr(L24(mp.mpf(1) / 2) - L24(rows[0][1][1]), 8), " では満たさない")
pen_pt = rows[0][1][1] * hinge2(c[1] - 1) + rows[0][1][0] * hinge2(c[0] - 1)
pen_ex = hinge2(2 * rows[0][1][1] - 1)
print("  罰則 E[<c-B>+^2] =", mp.nstr(pen_pt, 8), " 対 <E[c]-B>+^2 =", mp.nstr(pen_ex, 8))

# 正しい Birgin-Martinez の V (= max{G, lam/rho}、絶対値で比べる) に替えても同じ点にとどまるか
lam, rho, Vprev = mp.mpf(0), mp.mpf(2), None
for k in range(1, 8):
    f = [-rho / 2 * hinge2(c[i] - 1 - lam / rho) for i in range(2)]
    w = [q[i] * mp.e ** f[i] for i in range(2)]
    p = [wi / sum(w) for wi in w]
    G = 2 * p[1] - 1
    V = max(G, lam / rho)
    lam = max(mp.mpf(-10), min(mp.mpf(0), lam - rho * G))
    if not (k == 1 or abs(V) <= mp.mpf("0.5") * abs(Vprev)):
        rho = 2 * rho
    Vprev = V
print("  V を max{G, lam/rho} と |V| の比較に直しても: p(b) =", mp.nstr(p[1], 12), " rho =", rho, " lam =", lam)

# 母数を振る
print("  母数を振る (rho_init, alpha) → 極限の p(b), F(q)-F(pbar), 極限の G:")
for alpha in ["0.5", "1", "2"]:
    for ri in ["0.5", "1", "5", "20"]:
        rws = run_discrete(q, c, r, mp.mpf(1), mp.mpf(alpha), mp.mpf(ri), 2, mp.mpf("0.5"), -10, K=30)
        pb = rws[-1][1]
        print(f"    alpha={alpha:>3} rho_init={ri:>3}: p(b)={mp.nstr(pb[1], 8)} gap={mp.nstr(kl(pb, q), 8)} G={mp.nstr(rws[-1][2], 6)} rho_K={mp.nstr(rws[-1][4], 6)}")

print()
print("(B) 連続: q = N(0,1) on R, r = 0, c(x) = 1 + x, B = 1, alpha = 1, rho_init = 2, eta = 2, tau = 0.5")
phi = lambda x: mp.npdf(x)
lam, rho, Vprev = mp.mpf(0), mp.mpf(2), None
for k in range(1, 7):
    fk = lambda x: -rho / 2 * hinge2(1 + x - 1 - lam / rho)  # Eq.8 with c(x) = 1 + x, B = 1
    Z = mp.quad(lambda x: phi(x) * mp.e ** fk(x), [-mp.inf, 0, mp.inf])
    Ex = mp.quad(lambda x: x * phi(x) * mp.e ** fk(x), [-mp.inf, 0, mp.inf]) / Z
    KL = mp.quad(lambda x: phi(x) * mp.e ** fk(x) / Z * (fk(x) - mp.log(Z)), [-mp.inf, 0, mp.inf])
    G = Ex  # E_p[c] - B = E_p[x]
    V = min(G, -lam / rho)
    print(f"  k={k} E_p[c]-B={mp.nstr(G, 12)} KL(p||q)={mp.nstr(KL, 12)} lam={mp.nstr(lam, 6)} rho={mp.nstr(rho, 6)}")
    lam_next = max(mp.mpf(-10), min(mp.mpf(0), lam - rho * G))
    rho_next = rho if (k == 1 or V <= mp.mpf("0.5") * Vprev) else 2 * rho
    lam, rho, Vprev = lam_next, rho_next, V
print("  → 極限は実行可能 (G<0) で F = -KL < 0、実行可能な q は F(q) = 0。Theorem 5.4 の結論に反する。")
