# PH2_8883 反対尋問: Theorem 1 (式 3・4 の Lagrange 緩和 <=> max L_AAWR) を前の台本に頼らず確かめ直す。
# 前の台本との違い:
#  - 1 段の例を「吸収状態つきの本物の POMDP」として組み、(s,z) の MDP で Q・V・d_mu を連立方程式で解く
#    (Q = r と手で置かない)。方策は z ごとに分けず、全部の z の確率をまとめて 2 次元で数値最大化する。
#  - (3)(4) の制約つき問題を eps の格子で直接解き、pi_AAWR がどの eps でも解にならない事を見る。
#  - 乱数の POMDP は agent state を「直前 2 個の観測の窓」にして (前は今の観測だけ)、別の作り方で解く。
#  - 対照: z が s を決める (完全観測) 時は両者が一致する事 (MDP の AWR の場合) も見る。
import itertools
import numpy as np
import sympy as sp
from scipy.optimize import minimize, minimize_scalar


def solve_sz_mdp(T, E, R, P0, MU, gamma, zspace, z0_of_o, z_next):
    """(s,z) の MDP で Q(s,z,a)・V(s,z)・d_mu(s,z) を厳密に解く。
    T[s,a,s'], E[s,o], R[s,a], P0[s], MU[z,a]。z0_of_o(o) は最初の z、z_next(z,a,o') は次の z。"""
    nS, nA = R.shape
    nZ = len(zspace)
    idx = {(s, z): s * nZ + z for s in range(nS) for z in range(nZ)}
    N = nS * nZ
    # 推移 P[(s,z),(s',z')] (mu の下) と、行動つきの推移 Pa[(s,z),a,(s',z')]
    Pa = np.zeros((N, nA, N))
    for s, z, a in itertools.product(range(nS), range(nZ), range(nA)):
        for s2 in range(nS):
            for o2 in range(E.shape[1]):
                p = T[s, a, s2] * E[s2, o2]
                if p > 0:
                    Pa[idx[s, z], a, idx[s2, z_next(z, a, o2)]] += p
    P = np.einsum("ia,iaj->ij", np.array([MU[z] for s in range(nS) for z in range(nZ)]), Pa)
    r_sz = np.array([MU[z] @ R[s] for s in range(nS) for z in range(nZ)])
    V = np.linalg.solve(np.eye(N) - gamma * P, r_sz)
    Q = np.array([[R[s, a] + gamma * Pa[idx[s, z], a] @ V for a in range(nA)]
                  for s in range(nS) for z in range(nZ)])
    x0 = np.zeros(N)
    for s in range(nS):
        for o in range(E.shape[1]):
            x0[idx[s, z0_of_o(o)]] += P0[s] * E[s, o]
    d = (1 - gamma) * np.linalg.solve(np.eye(N) - gamma * P.T, x0)
    A = Q - V[:, None]
    return A.reshape(nS, nZ, nA), V.reshape(nS, nZ), d.reshape(nS, nZ), Pa, P, idx


def J_of(pi, T, E, R, P0, gamma, zspace, z0_of_o, z_next):
    """方策 pi[z,a] の真の収益 J = E[sum gamma^t r_t]。"""
    _, V, _, _, _, _ = solve_sz_mdp(T, E, R, P0, pi, gamma, zspace, z0_of_o, z_next)
    return sum(P0[s] * E[s, o] * V[s, z0_of_o(o)] for s in range(len(P0)) for o in range(E.shape[1]))


def objectives(A, d, MU, beta, eps):
    def obj3(pi):
        return float(np.sum(d[:, :, None] * pi[None] * A))

    def kl4(pi):
        dz = d.sum(0)
        return float(np.sum(dz * np.sum(pi * np.log(pi / MU), axis=1)))

    def lag(pi):
        return obj3(pi) - beta * (kl4(pi) - eps)

    def laawr(pi):
        return float(np.sum(d[:, :, None] * MU[None] * np.exp(A / beta) * np.log(pi)[None]))
    return obj3, kl4, lag, laawr


def pi_from_logits(th, nZ, nA):
    th = th.reshape(nZ, nA)
    e = np.exp(th - th.max(1, keepdims=True))
    return e / e.sum(1, keepdims=True)


def numeric_argmax(f, nZ, nA, seed=0, starts=30):
    rng = np.random.default_rng(seed)
    best = None
    for _ in range(starts):
        res = minimize(lambda th: -f(pi_from_logits(th, nZ, nA)), rng.normal(size=nZ * nA) * 2,
                       method="BFGS", options={"gtol": 1e-12, "maxiter": 5000})
        if best is None or res.fun < best.fun:
            best = res
    return pi_from_logits(best.x, nZ, nA)


print("=== (A) 1 段の例を本物の POMDP として解く ===")
# 状態 0=s1, 1=s2, 2=吸収。観測 0=o0 (s1,s2 で同じ), 1=o_abs。行動 0=a1, 1=a2。z = 今の観測。
T = np.zeros((3, 2, 3)); T[:, :, 2] = 1.0
E = np.array([[1.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
R = np.array([[1.0, 0.0], [0.0, 6.0], [0.0, 0.0]])
P0 = np.array([0.9, 0.1, 0.0])
MU = np.full((2, 2), 0.5)
zsp = [0, 1]
z0 = lambda o: o
zn = lambda z, a, o2: o2
for gamma in (0.5, 0.9):
    A, V, d, *_ = solve_sz_mdp(T, E, R, P0, MU, gamma, zsp, z0, zn)
    print(f"gamma={gamma}: A(s1,o0,.)={A[0,0].round(6)} A(s2,o0,.)={A[1,0].round(6)} "
          f"A(abs,o_abs,.)={A[2,1].round(6)}  d(s|o0)={(d[:2,0]/d[:2,0].sum()).round(6)}")
    for beta in (1.0, 0.5):
        obj3, kl4, lag, laawr = objectives(A, d, MU, beta, eps=0.05)
        pL = numeric_argmax(lag, 2, 2)
        pA = numeric_argmax(laawr, 2, 2)
        J = lambda pi: J_of(pi, T, E, R, P0, gamma, zsp, z0, zn)
        print(f"  beta={beta}: 緩和の最大化元 pi(.|o0)={pL[0].round(6)} pi(.|o_abs)={pL[1].round(6)}")
        print(f"            L_AAWR の最大化元 pi(.|o0)={pA[0].round(6)} pi(.|o_abs)={pA[1].round(6)}")
        print(f"            式(3): 緩和 {obj3(pL):+.6f} AAWR {obj3(pA):+.6f} mu {obj3(MU):+.6f} | "
              f"緩和の目的: 緩和 {lag(pL):+.6f} AAWR {lag(pA):+.6f} | J: 緩和 {J(pL):.6f} AAWR {J(pA):.6f} mu {J(MU):.6f}")

print("\n=== (B) 閉じた形を分数・記号で (beta=1) ===")
b = sp.Integer(1)
A1 = [sp.Rational(1, 2), -sp.Rational(1, 2)]
A2 = [-3, 3]
ps = [sp.Rational(9, 10), sp.Rational(1, 10)]
Abar = [ps[0] * A1[i] + ps[1] * A2[i] for i in range(2)]
pL1 = sp.exp(Abar[0] / b) / (sp.exp(Abar[0] / b) + sp.exp(Abar[1] / b))
w = [ps[0] * sp.exp(A1[i] / b) + ps[1] * sp.exp(A2[i] / b) for i in range(2)]
pA1 = w[0] / (w[0] + w[1])
print("Abar =", Abar, " pi_L(a1) =", sp.N(pL1, 12), " pi_AAWR(a1) =", sp.N(pA1, 12))
print("pi_AAWR(a1) < 1/2 か:", sp.N(pA1 - sp.Rational(1, 2), 12) < 0)

print("\n=== (C) (3)(4) の制約つき問題を eps ごとに直接解く (gamma=0.9) ===")
gamma = 0.9
A, V, d, *_ = solve_sz_mdp(T, E, R, P0, MU, gamma, zsp, z0, zn)
obj3, kl4, lag, laawr = objectives(A, d, MU, 1.0, 0.0)
pA = numeric_argmax(laawr, 2, 2)
print(f"pi_AAWR(a1|o0) = {pA[0,0]:.6f}, KL 制約の左辺 {kl4(pA):.6f}, 式(3) {obj3(pA):+.6f}")
for eps in (1e-4, 1e-3, 0.01, kl4(pA), 0.1, 0.5, 2.0):
    # o_abs では A=0 なので KL を使わない mu のままが最適。o0 の p だけを動かす (目的は p について単調)。
    def neg(p):
        pi = np.array([[p, 1 - p], [0.5, 0.5]])
        return -obj3(pi)
    cons = lambda p: eps - kl4(np.array([[p, 1 - p], [0.5, 0.5]]))
    res = minimize(lambda x: neg(x[0]), [0.5], bounds=[(1e-9, 1 - 1e-9)],
                   constraints=[{"type": "ineq", "fun": lambda x: cons(x[0])}], method="SLSQP")
    print(f"  eps={eps:.5f}: 解 p*={res.x[0]:.6f} 式(3)={-res.fun:+.6f}  (pi_AAWR の 式(3)={obj3(pA):+.6f})")

print("\n=== (D) beta を別の値 beta' に読み替えても緩和の解は pi_AAWR にならない ===")
Ab = (d[:2, 0] / d[:2, 0].sum()) @ A[:2, 0]
for bp in (0.01, 0.1, 1, 10, 100, 1e4):
    p = 1 / (1 + np.exp((Ab[1] - Ab[0]) / bp))
    print(f"  beta'={bp}: 緩和の解 pi(a1|o0) = {p:.6f}")
print("  -> どの beta' でも 1/2 より大きく、pi_AAWR(a1|o0) =", round(pA[0, 0], 6), "とは一致しない")

print("\n=== (E) 対照: z が s を決める時 (観測が s を見せる) は両者が一致する ===")
E_full = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
MU3 = np.full((3, 2), 0.5)
A, V, d, *_ = solve_sz_mdp(T, E_full, R, P0, MU3, 0.9, [0, 1, 2], z0, zn)
obj3, kl4, lag, laawr = objectives(A, d, MU3, 1.0, 0.05)
pL = numeric_argmax(lag, 3, 2)
pA = numeric_argmax(laawr, 3, 2)
print(f"  最大の差 (z が d で正の所) = {np.abs(pL - pA)[:2].max():.2e}")

print("\n=== (G) 付録 C の筋: Pi+ の解 pi*(a|s,z) を Pi へ KL 射影 (正規化 Z(s,z) を残す) ===")
T = np.zeros((3, 2, 3)); T[:, :, 2] = 1.0
E = np.array([[1.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
MU = np.full((2, 2), 0.5)
A, V, d, *_ = solve_sz_mdp(T, E, R, P0, MU, 0.9, zsp, z0, zn)
ps0 = d[:2, 0] / d[:2, 0].sum()
pistar = MU[0] * np.exp(A[:2, 0] / 1.0)
Zs = pistar.sum(1)
pistar /= Zs[:, None]
proj = numeric_argmax(lambda pi: float(ps0 @ (pistar @ np.log(pi[0]))), 1, 2)
print(f"  Z(s1,o0)={Zs[0]:.4f} Z(s2,o0)={Zs[1]:.4f}  射影 pi_P(.|o0)={proj[0].round(4)}  (閉じた形 {(ps0 @ pistar).round(4)})")

print("\n=== (H) Theorem 2 の証明の確かめ: d(s|z) が退化していないのに argmax が一致する例 ===")
ps2 = np.array([0.5, 0.5]); r2 = np.array([[2.0, 0.0], [0.0, 1.0]]); mu2 = np.array([0.5, 0.5])
A2 = r2 - (r2 @ mu2)[:, None]
pl2 = mu2 * np.exp(ps2 @ A2); pl2 /= pl2.sum()
pa2 = mu2 * (ps2 @ np.exp(A2)); pa2 /= pa2.sum()
print(f"  pi_SAWR(=pi_L)={pl2.round(8)} pi_AAWR={pa2.round(8)}")

print("\n=== (F) 乱数の POMDP、agent state = 直前 2 個の観測の窓 ===")
rng = np.random.default_rng(20261221)
nS, nO, nA_, gamma, beta = 3, 2, 2, 0.9, 1.0
START = nO
zlist = [(p, c) for p in range(nO + 1) for c in range(nO)]   # (前の観測 or START, 今の観測)
zid = {z: i for i, z in enumerate(zlist)}
z0w = lambda o: zid[(START, o)]
znw = lambda z, a, o2: zid[(zlist[z][1], o2)]
n_z, n_diff, n_neg, maxdiff, n_lagworse = 0, 0, 0, 0.0, 0
checked_numeric = False
for trial in range(300):
    T = rng.dirichlet(np.ones(nS), size=(nS, nA_))
    E = rng.dirichlet(np.ones(nO), size=nS)
    R = rng.normal(size=(nS, nA_)) * 2
    P0 = rng.dirichlet(np.ones(nS))
    MU = rng.dirichlet(np.ones(nA_), size=len(zlist))
    A, V, d, *_ = solve_sz_mdp(T, E, R, P0, MU, gamma, zlist, z0w, znw)
    dz = d.sum(0)
    pL = MU * np.exp(np.einsum("sz,sza->za", d, A) / np.where(dz > 0, dz, 1)[:, None] / beta)
    pL /= pL.sum(1, keepdims=True)
    w = np.einsum("sz,sza->za", d, np.exp(A / beta)) / np.where(dz > 0, dz, 1)[:, None]
    pA = MU * w
    pA /= pA.sum(1, keepdims=True)
    obj3, kl4, lag, laawr = objectives(A, d, MU, beta, 0.0)
    if not checked_numeric:
        # 閉じた形が全部の z をまとめた数値最大化と合うかを 1 回だけ確かめる
        nL = numeric_argmax(lag, len(zlist), nA_, starts=5)
        nAw = numeric_argmax(laawr, len(zlist), nA_, starts=5)
        live = dz > 1e-12
        print(f"  数値と閉じた形の差: 緩和 {np.abs(nL - pL)[live].max():.1e}, AAWR {np.abs(nAw - pA)[live].max():.1e}")
        checked_numeric = True
    if lag(pA) < lag(pL) - 1e-12:
        n_lagworse += 1
    for z in range(len(zlist)):
        if dz[z] < 1e-12:
            continue
        n_z += 1
        Abar = (d[:, z] / dz[z]) @ A[:, z, :]
        diff = np.abs(pL[z] - pA[z]).max()
        maxdiff = max(maxdiff, diff)
        n_diff += diff > 1e-6
        n_neg += (pA[z] @ Abar) < -1e-12
print(f"  z の数 {n_z}: 差が 1e-6 を超える z {n_diff}、差の最大 {maxdiff:.4f}、"
      f"pi_AAWR の z ごとの式(3) が負 (mu の 0 より悪い) の z {n_neg}")
print(f"  緩和の目的で pi_AAWR が pi_L に負ける POMDP: 300 個中 {n_lagworse}")
