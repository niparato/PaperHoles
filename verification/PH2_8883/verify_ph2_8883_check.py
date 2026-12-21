# PH2_8883 (AAWR, NeurIPS 2025) Theorem 1 の確かめ。
# Theorem 1: (3)(4) の Lagrange 緩和 (pi in Pi = Z -> Delta(A)) と max L_AAWR が同値、という主張。
# z ごとに独立に最大化できるので、3 つの方策をそれぞれ閉じた形と数値最適化の両方で求めて比べる。
#   pi_L   : max_pi E_{s|z} E_{a~pi}[A] - beta*KL(pi||mu)            (Lagrange 緩和)
#   pi_AAWR: max_pi E_{s|z} E_{a~mu}[exp(A(s,z,a)/beta) log pi(a|z)]   (式 2)
#   pi_SAWR: max_pi E_{a~mu}[exp(E_{s|z}A(s,z,a)/beta) log pi(a|z)]    (式 34-35)
import numpy as np
from scipy.optimize import minimize


def softmax_param(theta):
    e = np.exp(theta - theta.max())
    return e / e.sum()


def argmax_on_simplex(f, n, seed=0):
    # 単体の上の最大化を softmax の座標で解く (数値の確かめ用)
    best = None
    rng = np.random.default_rng(seed)
    for _ in range(20):
        res = minimize(lambda th: -f(softmax_param(th)), rng.normal(size=n), method="BFGS")
        if best is None or res.fun < best.fun:
            best = res
    return softmax_param(best.x)


def three_policies(ps, A, mu, beta):
    # ps: d(s|z) (長さ S)、A: (S, nA) の特権 advantage、mu: (nA,)
    Abar = ps @ A
    pi_L = mu * np.exp(Abar / beta); pi_L /= pi_L.sum()
    w = ps @ np.exp(A / beta)
    pi_A = mu * w; pi_A /= pi_A.sum()
    pi_S = pi_L.copy()  # SAWR の重みは exp(Abar/beta) なので閉じた形は pi_L と同じ
    lag = lambda p: p @ Abar - beta * np.sum(p * np.log(p / mu))
    aawr = lambda p: np.sum(mu * w * np.log(p))
    sawr = lambda p: np.sum(mu * np.exp(Abar / beta) * np.log(p))
    n = len(mu)
    num = (argmax_on_simplex(lag, n), argmax_on_simplex(aawr, n), argmax_on_simplex(sawr, n))
    return Abar, (pi_L, pi_A, pi_S), num, lag


# (1) 1 段の POMDP: 隠れ状態 s1 (確率 0.9), s2 (0.1)。観測は情報なし (z は 1 つ)。行動 a1, a2。
#     報酬 r(s1,a1)=1, r(s1,a2)=0, r(s2,a1)=0, r(s2,a2)=6。その後は報酬 0 の吸収状態 (観測も別)。
#     吸収状態では A=0 なので 3 つの方策とも mu のまま。比べるのは z=始めの観測 だけ。
print("(1) 1 段の例")
ps = np.array([0.9, 0.1])
r = np.array([[1.0, 0.0], [0.0, 6.0]])
mu = np.array([0.5, 0.5])
V = r @ mu
A = r - V[:, None]  # Q(s,z,a)=r(s,a) (その後 0)、V(s,z)=sum_a mu r
for beta in (0.5, 1.0, 2.0, 10.0):
    Abar, (pL, pA, pS), (nL, nA_, nS), lag = three_policies(ps, A, mu, beta)
    J = lambda p: ps @ (r @ p)
    kl = lambda p: np.sum(p * np.log(p / mu))
    print(f"  beta={beta}: Abar={Abar}  pi_L={pL.round(4)} (数値 {nL.round(4)})"
          f"  pi_AAWR={pA.round(4)} (数値 {nA_.round(4)})  pi_SAWR(数値)={nS.round(4)}")
    print(f"     式(3) の値: pi_L {pL @ Abar:+.4f}  pi_AAWR {pA @ Abar:+.4f}  mu {mu @ Abar:+.4f}"
          f" | KL: pi_L {kl(pL):.4f} pi_AAWR {kl(pA):.4f}"
          f" | 緩和の値: pi_L {lag(pL):+.4f} pi_AAWR {lag(pA):+.4f}"
          f" | J: pi_L {J(pL):.4f} pi_AAWR {J(pA):.4f} mu {J(mu):.4f}")

# (1a) 付録 C の筋 (Pi+ の解 pi*(a|s,z) を Pi へ KL 射影) でも、正規化 Z(s,z) を残すと AAWR と別物になる
beta = 1.0
Z = (np.exp(A / beta) @ mu)                       # Z(s,z) = sum_a mu(a|z) exp(A/beta)
pP = mu * (ps @ (np.exp(A / beta) / Z[:, None])); pP /= pP.sum()
nP = argmax_on_simplex(lambda p: np.sum(mu * (ps @ (np.exp(A / beta) / Z[:, None])) * np.log(p)), 2)
print(f"(1a) beta=1: KL 射影 pi_P={pP.round(4)} (数値 {nP.round(4)})  Z(s,z)={Z.round(4)}")

# (1b) Theorem 2 の証明 (Jensen の狭義不等式) だけでは argmax が違うとは言えない例:
#      d(s|z) が退化していない (0.5, 0.5) のに pi_L = pi_AAWR になる
ps2 = np.array([0.5, 0.5])
r2 = np.array([[2.0, 0.0], [0.0, 1.0]])
A2 = r2 - (r2 @ mu)[:, None]
_, (pL2, pA2, _), _, _ = three_policies(ps2, A2, mu, 1.0)
print(f"(1b) d(s|z)=(0.5,0.5) の例: pi_L={pL2.round(6)} pi_AAWR={pA2.round(6)}")

# (2) 一般の小さい POMDP (状態 3・観測 2・行動 2・gamma=0.9、z = 今の観測) を乱数で作り、
#     (s,z) の MDP で Q, V, d_mu を厳密に解いて、z ごとに pi_L と pi_AAWR を比べる。
print("(2) 乱数の POMDP")
rng = np.random.default_rng(7)
nS_, nO, nAct, gamma, beta = 3, 2, 2, 0.9, 1.0
diffs = []
for trial in range(200):
    T = rng.dirichlet(np.ones(nS_), size=(nS_, nAct))      # T[s,a,s']
    E = rng.dirichlet(np.ones(nO), size=nS_)                # E[s,o]
    R = rng.normal(size=(nS_, nAct))
    P0 = rng.dirichlet(np.ones(nS_))
    MU = rng.dirichlet(np.ones(nAct), size=nO)              # mu(a|o)
    # q(s,a) = R + gamma sum_{s'} T[s,a,s'] sum_{o'} E[s',o'] sum_{a'} MU[o',a'] q(s',a')
    K = np.einsum("sat,to,ob->satb", T, E, MU).reshape(nS_ * nAct, nS_ * nAct)
    q = np.linalg.solve(np.eye(nS_ * nAct) - gamma * K, R.reshape(-1)).reshape(nS_, nAct)
    Vso = np.einsum("ob,sb->so", MU, q)                      # V(s,o)
    Aso = q[:, None, :] - Vso[:, :, None]                   # A(s,o,a)
    # d_mu(s,o) = (1-gamma) sum_t gamma^t P(s_t=s,o_t=o)
    M = np.einsum("ob,sbt,tp->sotp", MU, T, E).reshape(nS_ * nO, nS_ * nO)
    x0 = (P0[:, None] * E).reshape(-1)
    d = (1 - gamma) * np.linalg.solve(np.eye(nS_ * nO) - gamma * M.T, x0)
    d = d.reshape(nS_, nO)
    for o in range(nO):
        ps_o = d[:, o] / d[:, o].sum()
        Abar = ps_o @ Aso[:, o, :]
        pL = MU[o] * np.exp(Abar / beta); pL /= pL.sum()
        w = ps_o @ np.exp(Aso[:, o, :] / beta)
        pA = MU[o] * w; pA /= pA.sum()
        diffs.append((np.abs(pL - pA).max(), pA @ Abar < 0))
mx = max(x for x, _ in diffs)
neg = sum(1 for _, b in diffs if b)
print(f"  z の数 {len(diffs)} のうち pi_L と pi_AAWR の差の最大 {mx:.4f}、"
      f"pi_AAWR の式(3) の値が負 (mu より悪い) の z の数 {neg}")
