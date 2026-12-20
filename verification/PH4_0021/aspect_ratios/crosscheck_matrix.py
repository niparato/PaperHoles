"""PH4_0021: 論文の式 (11) の行列 U を有限の次元で作り、q = (1/p) Tr (U + I)^{-1} を測る (numpy)。

E_xi は解析的に取る: y = eta + zeta (zeta ~ N(0, Delta T)) として
sigma(y) = c0(eta) + c1(eta) zeta + c2(eta) zeta^2 + zeta^3 と展開し、
Gaussian の同時モーメント E[zeta_i^k zeta_j^l] (k, l <= 3) を掛けて足す
(証明の第 3 節の、平均と共分散に分ける計算とは別の道筋)。
入力は反例 A (x = sqrt(S) G、S = 1/2 か 2) と、比べ用のガウス入力 (S = 1)。
ガウス入力では実際の式と論文の式が同じ値になる。d を大きくした時に、実測がどちらの値へ近づくかを見る。
使い方: crosscheck_matrix.py P N d1,d2,... reps
"""
import sys
import time

import numpy as np

from crosscheck_solve import actual_q, paper_q

theta = Delta = 0.5  # t = (log 2)/2


def U_matrix(P, N, d, mixture, rng):
    p, n = int(round(P * d)), int(round(N * d))
    W = rng.standard_normal((p, d))
    T = W @ W.T / d
    S = rng.choice([0.5, 2.0], p=[2 / 3, 1 / 3], size=n) if mixture else np.ones(n)
    X = rng.standard_normal((d, n)) * np.sqrt(S)
    eta = np.sqrt(theta) * (W @ X) / np.sqrt(d)  # p x n
    Rm = Delta * T  # Cov(zeta)
    s = np.diag(Rm).copy()
    C0 = eta**3 + eta**2 - 1
    C1 = 3 * eta**2 + 2 * eta
    C2 = 3 * eta + 1
    C2s = C2 * s[:, None]
    c1sum = C1.sum(axis=1)
    U = C0 @ C0.T                                  # (k, l) = (0, 0)
    t = C0 @ C2s.T
    U += t + t.T                                   # (0, 2), (2, 0)
    U += Rm * (C1 @ C1.T)                          # (1, 1)
    t = 3 * Rm * np.outer(c1sum, s)
    U += t + t.T                                   # (1, 3), (3, 1)
    U += C2s @ C2s.T + 2 * Rm**2 * (C2 @ C2.T)     # (2, 2)
    U += n * (9 * Rm * np.outer(s, s) + 6 * Rm**3)  # (3, 3)
    return U / n


def q_of(U, w=1.0):
    ev = np.linalg.eigvalsh(U)
    assert ev.min() > -1e-8  # U は半正定値
    return float(np.mean(1.0 / (ev + w)))


if __name__ == "__main__":
    P, N = float(sys.argv[1]), float(sys.argv[2])
    ds = [int(z) for z in sys.argv[3].split(",")]
    reps = int(sys.argv[4])
    print(f"P={P} N={N}: actual(mixture) {actual_q(P, N):.6f}  paper {paper_q(P, N):.6f}", flush=True)
    rng = np.random.default_rng(int(1000 * P + N))
    for d in ds:
        for mixture in (True, False):
            t0 = time.time()
            qs = [q_of(U_matrix(P, N, d, mixture, rng)) for _ in range(reps)]
            tag = "mixture " if mixture else "gaussian"
            print(f"d={d:>5} {tag} q = {np.mean(qs):.6f} +- {np.std(qs) / np.sqrt(max(reps - 1, 1)):.6f}  ({reps} runs, {time.time() - t0:.0f}s)", flush=True)
