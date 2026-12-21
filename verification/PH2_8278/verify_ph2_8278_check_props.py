# PH2_8278 の Proposition 4.1 (ν の側) と Proposition 4.2 (等号) の確かめ。
# 攻撃は組み立てない。小さな行列と確率ベクトルだけの抽象の計算。
from fractions import Fraction as F
from itertools import product
import math

# ---------- Proposition 4.2 ----------
# 1 状態・行動 2 つ。Q(a_i, a) は固定 (付録 A.4 の「Q を固定」の仮定)。
# 本当の最悪: pi_hat = eps*pi_a + (1-eps)*pi_b、nu = xi*nu_a + (1-xi)*nu_b ((7) の N->inf)、
# pi_a, nu_a は単体の上を自由に動く。双線形なので最小は頂点で取る。
def true_worst(Q, pib, nub, eps, xi):
    n = len(pib)
    best = None
    for i, j in product(range(n), range(n)):
        pa = [F(int(k == i)) for k in range(n)]
        na = [F(int(k == j)) for k in range(n)]
        ph = [eps * pa[k] + (1 - eps) * pib[k] for k in range(n)]
        nu = [xi * na[k] + (1 - xi) * nub[k] for k in range(n)]
        v = sum(ph[a] * nu[b] * Q[a][b] for a in range(n) for b in range(n))
        best = v if best is None or v < best else best
    return best


def coop(Q, pib, nub):
    n = len(pib)
    return sum(pib[a] * nub[b] * Q[a][b] for a in range(n) for b in range(n))


def qnorms(Q, pib, nub, q):
    # 論文の ||Q^i(s,a^i,mu,nu)||_q の読み方の候補
    n = len(pib)
    ent = sum(abs(float(Q[a][b])) ** q for a in range(n) for b in range(n)) ** (1 / q)
    row = sum(abs(float(sum(Q[a][b] * nub[b] for b in range(n)))) ** q for a in range(n)) ** (1 / q)
    mx = max(abs(float(Q[a][b])) for a in range(n) for b in range(n))
    return {'entrywise': ent, 'Q nu_b over a_i': row, 'max-entry': mx}


def report(name, Q, pib, nub, eps, xi, p=2):
    q = p / (p - 1)
    tw = true_worst(Q, pib, nub, eps, xi)
    cb = coop(Q, pib, nub)
    print(f"[{name}] eps={eps} xi={xi} p={p}")
    print(f"  cooperative B^pi_b = {cb}  ({float(cb):.6f})")
    print(f"  true worst-case min_pi_a B^pi_hat = {tw}  ({float(tw):.6f})")
    for k, nq in qnorms(Q, pib, nub, q).items():
        for scale_name, s in [('as printed', 1.0), ('with 2^(1/p) kept', 2 ** (1 / p))]:
            kappa = float(eps + xi + eps * xi) * s
            br = float(cb) - kappa * nq
            print(f"  B^R ({k}, {scale_name}) = {br:.6f}  gap to true = {float(tw) - br:.6f}")


# 例 1: Q が行動によらず一定 (報酬も遷移も行動によらない MDP、Q = 1/(1-gamma))
gamma = F(9, 10)
c = 1 / (1 - gamma)
Q1 = [[c, c], [c, c]]
report('constant Q', Q1, [F(1, 2), F(1, 2)], [F(1, 2), F(1, 2)], F(1), F(1, 10))

# 例 2: 一般の Q
Q2 = [[F(3), F(1)], [F(0), F(2)]]
report('generic Q', Q2, [F(1), F(0)], [F(1, 2), F(1, 2)], F(1, 2), F(1, 4))

# ---------- Proposition 4.1 の ν の側 ----------
# 主張: P(| ||nu - nu_b||_p - 2^(1/p) xi | >= delta) <= 2 exp(-2 N delta^2 / 2^(2/p))
# 例: 行動 2 つ、pi_a = pi_b = 「いつも行動 0」(決定的)。全員 eps_i = 1 なので xi = 1。
# nu も nu_b も確率 1 で (1, 0) なので ||nu - nu_b||_p = 0。
print()
for p in [1, 2]:
    for N in [1, 2, 5, 10, 100]:
        xi = 1.0
        delta = 2 ** (1 / p)  # | 0 - 2^(1/p) | = 2^(1/p) >= delta が確率 1
        lhs = 1.0
        rhs = 2 * math.exp(-2 * N * delta**2 / 2 ** (2 / p))
        print(f"Prop4.1 p={p} N={N:3d}: P(...)={lhs}  bound={rhs:.3e}  holds={lhs <= rhs}")
