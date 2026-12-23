"""「A Certified Unlearning Approach without Access to Source Data」(ICML 2025) の
Theorem 4.2 と 4.3 の反例を計算し直す (差と上界は分数で厳密に、最後の δ だけ浮動小数)。

設定: 標本は z1 = (x=1, y=+1) と z2 = (x=2, y=-1) の 2 種類、損失は (x/2)(w - y)^2、w は [-10, 10]。
L = 22、alpha = 1、beta = 2、gamma = 1。D と代わりのデータ Ds はどちらも n 個。z2 を 1 個忘れる (m = 1)。
主張 (Theorem 4.2): |学習し直した w - 式 (3) の忘却の後の w| <= Delta (式 (5))
"""
from fractions import Fraction as F
from math import erf, exp, log, sqrt

L, ALPHA, BETA, GAMMA, M = 22, 1, 2, 1, 1


def gap_and_bound(n, d_z1, ds_z1, tv):
    """D の z1 が d_z1 個、Ds の z1 が ds_z1 個の時の、実際の差と Delta。"""
    h_d, h_ds = 2 * n - d_z1, 2 * n - ds_z1  # n 倍した Hessian (z1 は 1、z2 は 2 を足す)
    w = F(d_z1 - 2 * (n - d_z1), h_d)
    grad = 2 * (w + 1)  # 忘れる z2 での勾配
    retrained = F(d_z1 - 2 * (n - d_z1 - 1), h_d - 2)
    assert w + grad / (h_d - 2) == retrained  # 2 次式なので、正しい Hessian の Newton 法 1 歩と一致する
    unlearned = w + grad / (h_ds - 2)
    bound = F(2 * GAMMA * L * M**2, ALPHA**3 * n**2) + grad * 2 * M * n * BETA * tv / (n * ALPHA - M * BETA) ** 2
    return abs(retrained - unlearned), bound


def show(label, n, d_z1, ds_z1, tv=F(0)):
    gap, bound = gap_and_bound(n, d_z1, ds_z1, tv)
    print(f"{label}: gap = {float(gap):.6e}, Delta = {float(bound):.6e}, ratio = {float(gap / bound):.3f}")
    return gap, bound


def normal_cdf(x):
    return (1 + erf(x / sqrt(2))) / 2


print("same distribution, TV = 0 (counts one standard deviation away from n/2 in each direction)")
for n in (10**4, 10**6, 10**8):
    k = int(sqrt(n)) // 2
    gap, bound = show(f"  n = {n}, k = {k}", n, n // 2 + k, n // 2 - k)
    assert gap > bound

n, eps, delta = 10**6, 0.5, 1e-5
gap, bound = gap_and_bound(n, n // 2 + 500, n // 2 - 500, F(0))
sigma = float(bound) / eps * sqrt(2 * log(1.25 / delta))
r = float(gap) / sigma
actual = normal_cdf(r / 2 - eps / r) - exp(eps) * normal_cdf(-r / 2 - eps / r)
print(f"Theorem 4.3 at n = 10^6, eps = {eps}: target delta = {delta}, delta actually needed = {actual:.4f}")

print("different distributions, TV = 0.01 (P(z1) = 0.505 and 0.495)")
gap, bound = show("  n = 1000000, 3n/4 and n/4 copies of z1", n, 3 * n // 4, n // 4, F(1, 100))
assert gap > bound
