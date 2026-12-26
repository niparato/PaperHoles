import math
from fractions import Fraction


def plays_with_restarts(L, n1, N):
    # Plays of expert 2 in rounds n1+1..N if every stage starts with expert 1,
    # and the number of stages begun in these rounds.
    plays, stages, done, r = 0, 0, n1, 2
    while done < N:
        rounds = min(math.ceil(2 * L * 4 ** r), N - done)
        plays += rounds // 2
        done += rounds
        stages += 1
        r += 1
    return plays, stages


def instance(K):
    m = K
    T = K ** 6
    delta = Fraction(1, K ** 2)
    losses = [Fraction(0), delta] + [Fraction(1)] * (K - 2)
    costs = [Fraction(0)] * K
    L = 2 * math.log(2 * K * T)
    n1 = math.ceil(8 * L)
    n2 = math.ceil(32 * L)
    N = math.floor(L * K ** 4)
    radius1 = math.sqrt(L / (2 * n1))
    assert K >= 16 and K & (K - 1) == 0 and 1 <= m <= K
    assert all(0 <= x <= 1 for x in losses + costs)
    assert losses[0] == 0 and all(x > losses[0] for x in losses[1:])
    assert float(delta) <= 2 * radius1 < 1
    assert n1 < N < T and N <= 2 * L * K ** 4
    # In the first stage every expert has n1 observations. Later both
    # survivors are observed every round, so their counts remain equal.
    plays2 = (N - n1) // 2
    regret_lower = plays2 * delta
    # Restarting the order in each stage loses at most one play per stage. In
    # stage one, experts 1 and 2 are played at most ceil(n1/K) times each, and
    # every other play loses 1; this outweighs the missing plays.
    restarted, stages = plays_with_restarts(L, n1, N)
    assert restarted >= plays2 - stages
    assert n1 - 2 * math.ceil(n1 / K) + restarted * delta >= regret_lower
    H = sum((1 / x for x in losses[1:]), Fraction())
    assert H == K ** 2 + K - 2
    coefficient = math.log(K * T) * float(H) / m
    return T, L, n1, n2, N, plays2, regret_lower, coefficient


K = 16
T, L, n1, n2, N, plays, lower, coeff = instance(K)
left, right = math.ceil(n2 / 2), math.ceil(n2 / K)
assert left > right
assert lower > 15 * coeff + 2
# These exact bounds justify the family argument: n1 <= 8L+1,
# N >= LK^4-1, and floor(x/2) >= (x-1)/2. For K>=16,
# L=2 log(2K^7), so the resulting ratio to the theorem's coefficient
# grows linearly in K; the following checks are illustrative only.
for k in (16, 32, 64):
    t, l, first, second, end, count, bound, c = instance(k)
    assert float(bound) >= (l * k**4 - 8*l - 3) / (2*k**2)
    assert c <= 7 * math.log(k) * (k + 1)

print(f'K={K}, T={T}, L={L}, n1={n1}, n2={n2}, N={N}')
print(f'plays={plays}, regret >= {lower}, about {float(lower):.2f}')
print(f'claimed right side about {coeff:.2f}C+2')
print(f'proof step: {left} <= {right} is false')
print('OK')
