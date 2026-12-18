"""PH2_4080 (AISTATS 2026「Secretary Problem with Predictions and Ordering」) Theorem 1 の反例で、期待値の比を確かめる。

Theorem 1 は Algorithm 1 (τ=0.3887, p0=0.5416, θ=0.627, p1=0.08345, prob=0.5) の競争比が max{0.229, (1−ε)/(1+ε)} 以上と言う。
扱う例: 最良の候補 a は予測でも 1 位、予測 2 位の b は価値も 2 位、どちらも予測が大きく外れる (|1 − 予測/真値| > θ)。
ほかの候補は予測が正確で、価値は b より低い。a が b より先に来ると、閾値 X = (1−θ)·(b の予測) が 1 を超えて a を捨て、
その後は誰も選ばれず、最後に来た候補が返る。
1. 場合分けの式 (論文の δ → 0 の極限) で、期待値 ÷ 最良の価値を有理数で出す。
2. Algorithm 1 の擬似コードを行のとおりに動かす模擬 (δ = 1e-9、a 以外の到着時刻は独立な一様乱数、a の到着時刻は
   論文の 3 点の分布、乱数の種は固定) で、式の値と合うかを見る。
例: 記録の 4 人 (真値 1, 0.01, 0.005, 0.0025、予測 4, 3, 0.005, 0.0025)、反対尋問の 5 人 (真値 1, 1/50, 17/1000, 13/1000, 11/1000、
予測 5, 4, 17/1000, 13/1000, 11/1000)、価値を半分ずつにした 5 人 (1, 0.01, 0.005, 0.0025, 0.00125、予測 4, 3, …)、
候補を増やして 2 位以下の価値を 0 に近づけた極限。
使い方: python verify_ph2_4080.py
"""
import math
import random
from fractions import Fraction as F

TAU, P0, THETA, P1, PROB = F("0.3887"), F("0.5416"), F("0.627"), F("0.08345"), F("0.5")


def exact_ratio(values, preds):
    """δ → 0 の期待値の比。values[0] = a (最良)、values[1] = b、残りは予測が正確で b より低い候補。"""
    a, b, others = values[0], values[1], values[2:]
    assert (1 - THETA) * preds[1] > a, "a が先に来ても捨てられない例"
    assert all(o < b and p == o for o, p in zip(others, preds[2:])) and preds[0] > preds[1] > max(preds[2:])
    m = len(others)
    avg = sum(others) / m  # 最後に来たのがほかの候補なら、どれも同じ確からしさ
    p_b_last = (1 - TAU ** (m + 1)) / ((m + 1) * (1 - TAU))  # t_b ~ U(τ, 1) が b とほかの中で最後になる確率
    after = p_b_last * b + (1 - p_b_last) * avg  # a が b より先: 最後に来た候補 (a は最後にならない)
    # t_a = τ: b が τ より前なら、ほかが全員 τ より前の時だけ a が最後で返る。行 22 の t > τ (等号なし) で a は選ばれない
    at_tau = TAU * (TAU ** m * a + (1 - TAU ** m) * avg) + (1 - TAU) * after
    at_tau_delta = TAU * a + (1 - TAU) * after  # t_a = τ + δ: b が τ より前なら a
    at_one = TAU * a + (1 - TAU) * b  # t_a = 1: b が τ より後なら b が記録を更新して選ばれる
    return (P0 * at_tau + P1 * at_tau_delta + (1 - P0 - P1) * at_one) / a


def simulate(values, preds, runs, seed=20261218):
    """Algorithm 1 を行のとおりに動かす。返り値は 選んだ価値の平均 ÷ 最良の価値。"""
    rng = random.Random(seed)
    tau, p0, theta, p1, prob, delta = float(TAU), float(P0), float(THETA), float(P1), float(PROB), 1e-9
    v, vh = [float(x) for x in values], [float(x) for x in preds]
    i_hat, j_hat, k_hat = sorted(range(len(v)), key=lambda k: -vh[k])[:3]  # 行 2
    total = 0.0
    for _ in range(runs):
        t = [rng.random() for _ in v]  # 行 3
        u = rng.random()
        t[i_hat] = tau if u < p0 else tau + delta if u < p0 + p1 else 1.0
        mode, x, best, chosen = "prediction", -math.inf, -math.inf, None
        for i in sorted(range(len(v)), key=lambda k: t[k]):  # 行 4・6
            best = max(best, v[i])  # 行 7
            if abs(1 - vh[i] / v[i]) > theta:  # 行 8〜19
                if i == i_hat and mode == "prediction":
                    x = (1 - theta) * vh[j_hat]
                elif i == j_hat and x > -math.inf:
                    x = (1 - theta) * vh[k_hat] if rng.random() <= prob else -math.inf
                else:
                    x = -math.inf
                mode = "secretary"
            if mode == "prediction" and i == i_hat and t[i] >= tau:  # 行 20
                chosen = i
                break
            if mode == "secretary" and t[i] > tau and v[i] >= best and v[i] >= x:  # 行 22
                chosen = i
                break
        if chosen is None:  # 行 24: 最後に来た候補
            chosen = max(range(len(v)), key=lambda k: t[k])
        total += v[chosen]
    return total / runs / max(v)


def main():
    examples = [("記録の 4 人", [F(1), F("0.01"), F("0.005"), F("0.0025")], [F(4), F(3), F("0.005"), F("0.0025")]),
                ("反対尋問の 5 人", [F(1), F(1, 50), F(17, 1000), F(13, 1000), F(11, 1000)],
                 [F(5), F(4), F(17, 1000), F(13, 1000), F(11, 1000)]),
                ("価値を半分ずつにした 5 人", [F(1), F("0.01"), F("0.005"), F("0.0025"), F("0.00125")],
                 [F(4), F(3), F("0.005"), F("0.0025"), F("0.00125")])]
    runs = 2_000_000
    for label, values, preds in examples:
        exact = exact_ratio(values, preds)
        sim = simulate(values, preds, runs)
        # 選んだ価値 ÷ 最良の価値は [0, 1] に入るので、標準誤差は 0.5/√回数 を超えない (上界であって推定値ではない)
        print(f"{label}: 厳密な値 {exact} ≈ {float(exact):.9f}、模擬 {sim:.4f} "
              f"({runs:,} 回、標準誤差の上界 {0.5 / math.sqrt(runs):.7f})")
    p_best = P0 * TAU ** 3 + (1 - P0) * TAU
    print(f"記録の 4 人の上限 0.01 + 0.99·P(a を選ぶ) = {float(F('0.01') + F('0.99') * p_best):.6f}、P(a を選ぶ) = {float(p_best):.10f}")
    limit = (1 - P0) * TAU
    print(f"候補を増やし 2 位以下の価値を 0 に近づけた極限 (1 − p0)·τ = {limit} = {float(limit):.8f}")
    # 人数を増やすと、a を選ぶ確率は (1 − p0)·τ に、b を選ぶ確率は t_a = 1 で b が τ より後の (1 − p0 − p1)·(1 − τ) に近づく
    b_limit = (1 - P0 - P1) * (1 - TAU)
    fixed = limit + F(2, 10 ** 6) * b_limit + F(1, 10 ** 6) * (1 - limit - b_limit)
    print(f"以下は b の価値 2e-6、ほかの候補の価値 1e-6 に固定した近い例。この設定で人数だけを増やした極限は {float(fixed):.10f}")
    for m in (3, 10, 30):
        others = [F(1, 10 ** 6)] * m
        print(f"  ほかが {m} 人 (価値 1e-6、b も 2e-6): {float(exact_ratio([F(1), F(2, 10 ** 6)] + others, [F(4), F(3)] + others)):.6f}")
    print(f"論文の保証 0.229 との差 (4 人の例): {0.229 - float(exact_ratio(examples[0][1], examples[0][2])):.6f}")


if __name__ == "__main__":
    main()
