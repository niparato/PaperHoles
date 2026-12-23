"""「Trajectory-Aware Certified Decentralized Unlearning via SGD Stability」(ICML 2026) の
Theorem 4.4 の反例を、分数の厳密な計算で確かめ直す。

設定: client は 3 人、x は 1 次元、局所の更新は 1 ラウンドに 1 回 (K=1)、学習率 1/2。
client i の損失は (x - a_i)^2 / 2、a = (0, 0, 1)。初期値は全員 0。3 人目を消す。
主張: S(t, c) <= sum_{p=0}^{t-1} G^{(t-p-1)K} * |x_c^p - xbar^p| / (N-1)   (式 (8))
S(t, c) は、全員で学習した平均のモデルと、3 人目を除いて学習し直した平均のモデルの差 (式 (4))。
"""
from fractions import Fraction as F

A = [F(0), F(0), F(1)]
GAMMA, N, ROUNDS = F(1, 2), 3, 10
# Table 2 の安定性の係数 G (L = 1、強凸の定数も 1): 強凸 1 - γLλ/(L+λ)、凸 1、非凸 1 + γL
G = {"strongly convex": F(3, 4), "convex": F(1), "non-convex": F(3, 2)}
MIXING = {
    "complete mixing (rho = 0)": [[F(1, 3)] * 3] * 3,
    "partial mixing (rho = 1/16)": [[F(1, 2) if i == j else F(1, 4) for j in range(3)] for i in range(3)],
}


def train(targets, mixing):
    """局所の更新 → 混合、を繰り返し、各ラウンドの混合の後のモデルを並べて返す。"""
    x = [F(0)] * len(targets)
    history = [x]
    for _ in range(ROUNDS):
        local = [v - GAMMA * (v - a) for v, a in zip(x, targets)]
        x = [sum(w * v for w, v in zip(row, local)) for row in mixing]
        history.append(x)
    return history


def mean(x):
    return sum(x) / len(x)


retrained = train(A[:2], [[F(1, 2)] * 2] * 2)
for name, mixing in MIXING.items():
    full = train(A, mixing)
    print(name)
    for t in (1, 2, 5, 10):
        sensitivity = abs(mean(retrained[t]) - mean(full[t]))
        omega = [abs(full[p][2] - mean(full[p])) / (N - 1) for p in range(t)]
        bounds = {k: sum(g ** (t - p - 1) * omega[p] for p in range(t)) for k, g in G.items()}
        print(f"  t={t}: S = {float(sensitivity):.4f}, bound = "
              + ", ".join(f"{float(b):.4f} ({k}){' VIOLATED' if sensitivity > b else ''}" for k, b in bounds.items()))
        if t <= 2:
            assert all(sensitivity > b for b in bounds.values())
print("S(1, c) =", abs(mean(retrained[1]) - mean(train(A, MIXING["complete mixing (rho = 0)"])[1])), "and the bound at t = 1 is 0")
