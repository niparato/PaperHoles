from collections import Counter, defaultdict
from fractions import Fraction as F
from math import ceil, exp
from random import Random

print('Theorem 4.3(b), Definitions 4.1 and 4.2, Proposition 4.8, Appendix D.5 pp. 33-35')
eps = F(1, 3)
base = F(9, 5)
# x + x^(3/2) - 4 has the sign of x^3 - (4-x)^2 here.
assert 1**3 < (4-1)**2 and base**3 > (4-base)**2 and 1 < base < 2

# Algorithm 2 through the first promotion and replenishment.
level_zero = []
T = 0
for arm in ('B', 'best', 'other'):
    level_zero.append(arm)
    T += 1
promotion_cost = ceil(base)  # 1 < r0 < base < 2
T += promotion_cost + 1
N = 4*T
p = F(1, 8)
laws = [{F(1, 2): 1}] + [{F(3, 8): 1}]*(2*T-1) + [{p: 1}]*(2*T-1) + [{0: 1-p, 1: p}]
assert len(laws) == N
for law in laws:
    assert sum(law.values()) == 1 and all(0 <= x <= 1 and w > 0 for x, w in law.items())
means = [sum(x*w for x, w in law.items()) for law in laws]
assert means == sorted(means, reverse=True) and means[0] > means[1]
gaps = [means[0]-x for x in means]
near, good = (sum(d < x for d in gaps) for x in (eps/2, eps))
H = max(i/d**2 for i, d in enumerate(gaps, 1) if d >= eps)/near
assert near == good == 2*T and gaps[-1] == F(3, 8) > eps and H == F(128, 9)
assert len(level_zero)+1 <= T < N-good and T == 6
miss = 1-F(T, N)
assert miss == F(3, 4)
print('T, N, counts, last gap, H, miss lower bound:', T, N, near, good, gaps[-1], H, miss)


def sample_bound(k):
    total = 0
    for j in range(k+1):
        assert 3*2**j == 2**(j+1) + 2**j
        total += ceil(base**j)
    return total


M = sample_bound(T.bit_length()-1)
assert M >= 1 + promotion_cost
samples = [1]*M
assert all(F(sum(samples[:n]), n) > max(means[:-1]) for n in range(1, M+1))
print('M, failure lower bound:', M, laws[-1][1]**M / N)

# For any completed budget in [2^k, 2^(k+1)), compare negative logs.
# ln 2 < 1, ln 8 < 3, ln(log2 N) < k+3. Test unit constants;
# the text gives the limiting argument for every positive constant.
k = 160
M = sample_bound(k)
loss_upper = k+3 + 3*M
claim_lower = F(2**k, k+3)/H - (k+3)
ni_lower = F(2**k, k)/H
assert loss_upper < claim_lower
assert 1/(1+ni_lower) < miss  # exp(-x) <= 1/(1+x)
print('k, M, -ln(event) upper, -ln(bound) lower, NI upper:',
      k, M, loss_upper, claim_lower, 1/(1+ni_lower))

# Appendix D.5, Part 2, Step 2: a run of Algorithm 2 on the example, B first with all rewards equal to one.
low, high = F(1), base
for _ in range(100):  # bisection for r0
    mid = (low+high)/2
    low, high = (mid, high) if mid**3 < (4-mid)**2 else (low, mid)
pulls = [ceil(low**j) for j in range(20)]
assert pulls == [ceil(high**j) for j in range(20)]


def run(arms, target):
    """Algorithm 2 until an outer iteration ends with at least target pulls. An arm is (mean, empirical mean)."""
    box, reached, reversals = defaultdict(list), Counter(), []
    fresh, top, spent = iter(arms), 0, 0
    while spent < target:
        for a in range(top, -1, -1):
            for j in range(max((j for b, j in box if b == a), default=0), -1, -1):
                if len(box[a, j]) == 3 and len(box[a+1, 0]) < 3 and len(box[a, j+1]) < 3:
                    trio = sorted(box[a, j], key=lambda arm: arm[1])
                    reversals += [x for i, x in enumerate(trio) for y in trio[:i] if x[0] < y[0]]
                    box[a, j] = []
                    box[a, j+1].append(trio[1])
                    box[a+1, 0].append(trio[2])
                    reached[a+1] += 1
                    spent += pulls[a+1]
        top = max((b for (b, j), held in box.items() if j == 0 and held), default=0)
        if len(box[0, 0]) < 3:
            box[0, 0].append(next(fresh))
            reached[0] += 1
            spent += 1
    return spent, reached, reversals, max(box[top, 0], key=lambda arm: arm[1])


T = run([(p, p)]*3000, 3000)[0]  # completed budgets do not depend on the arms
B = (p, F(1))
others = [(F(1, 2),)*2] + [(F(3, 8),)*2]*(2*T-1) + [(p, p)]*(2*T-1)
spent, reached, reversals, returned = run([B] + Random(1).sample(others, T), T)
assert spent == T and returned == B and set(reversals) == {B}
for s in range(max(reached)+1):  # arms promoted s times, T/2^s, count of the proof with rho < r0 < base < 2
    assert reached[s] <= F(T, 2**s) < 2*T/base**(s+1)
print('T, near-best arms, arms promoted 0, 1, 2, ... times, reversals (all by B):',
      T, 2*T, [reached[s] for s in range(max(reached)+1)], len(reversals))

# Repair: at most N/2^j arms reach level j, so T <= N*sum(ceil(r0^j)/2^j) <= 12N = O(N).
# With N_{eps/2} <= m and last gap <= 1, H >= N/m, so the exponent in (b) is at most 12*c2*m/log2(N).
per_arm = 1/(1-base/2) + 2
assert per_arm == 12 and T <= per_arm*reached[0]
for k in (40, 80, 160):  # m = 10, c2 = 1
    assert k*exp(-per_arm*10/k) > 1
    print('log2(N), right side of (b) at least:', k, round(k*exp(-per_arm*10/k), 2))
print('OK')
