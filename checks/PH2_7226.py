from fractions import Fraction as F
from itertools import product
from math import lcm, log, prod

bits = (0, 1)
N = len(bits)
gamma = F(1, 2)
data = [[(s, 0, m, s) for s in bits] for m in bits]
assert 0 <= gamma < 1
for m, dataset in enumerate(data):
    assert {(s, a) for s, a, r, t in dataset} == {(0, 0), (1, 0)}
    assert all(r == m and t == s for s, a, r, t in dataset)


def feature(transition):
    s = transition[0]
    hidden = (s, s, s)
    return F(sum(hidden), len(hidden))


# Joint law indexed by task, pair of sampled features, router output.
joint = {}
for m, pair, z in product(bits, product(*data), bits):
    hs = tuple(map(feature, pair))
    router = F(3, 4) if z == hs[m] else F(1, 4)
    joint[m, hs, z] = router / N / prod(map(len, data))
assert sum(joint.values()) == 1 and min(joint.values()) > 0


def prob(event):
    return sum(p for row, p in joint.items() if event(*row))


prior = {i: prob(lambda m, hs, z: m == i) for i in bits}
pz = {j: prob(lambda m, hs, z: z == j) for j in bits}
assert set(prior.values()) == set(pz.values()) == {F(1, 2)}
for i, a, b in product(bits, repeat=3):
    assert prob(lambda m, hs, z: m == i and hs == (a, b)) == prior[i] / 4
assert prob(lambda m, hs, z: hs[0] != hs[1]) == F(1, 2)

score = {}
for h, j in product(bits, repeat=2):
    ph = prob(lambda m, hs, z: hs[m] == h)
    phz = prob(lambda m, hs, z: hs[m] == h and z == j)
    score[h, j] = phz / ph / pz[j]
    assert score[h, j] == (F(3, 2) if h == j else F(1, 2))

info, average = {}, {}
for i, j in product(bits, repeat=2):
    pmz = prob(lambda m, hs, z: m == i and z == j)
    assert pmz / prior[i] == F(1, 2)
    assert prob(lambda m, hs, z: m == i and z == j == hs[m]) / pmz == F(3, 4)
    info[i, j] = pmz / (prior[i] * pz[j])
    average[i, j] = sum(score[h, j] * prob(lambda m, hs, z: m == i and hs[m] == h)
                        for h in bits) / prior[i]
    assert average[i, j] == info[i, j] == 1

# Represent E log X exactly by exp(D E log X), with integer exponents.
D = lcm(*(p.denominator for p in joint.values()))
lhs = rhs = proof_left = proof_right = F(1)
for (m, hs, z), p in joint.items():
    k = int(D * p)
    query = score[hs[m], z]
    denom = sum(score[h, z] for h in hs)
    if hs[0] == hs[1]:
        assert N * query / denom == 1
    else:
        assert denom == 2
    lhs *= info[m, z] ** k
    rhs *= (N * query / denom) ** k
    proof_left *= query ** k
    proof_right *= average[m, z] ** k

# Repair: one fresh trajectory per task, drawn independently of the task and of z.
repaired = F(1)
for i, j, pair in product(bits, bits, product(*data)):
    hs = tuple(map(feature, pair))
    p = prob(lambda m, _, z: m == i and z == j) / prod(map(len, data))
    assert (D * p).denominator == 1
    repaired *= (N * score[hs[i], j] / sum(score[h, j] for h in hs)) ** int(D * p)

base = score[0, 0] ** 3 * score[0, 1]
assert base == F(27, 16)
assert rhs ** 8 == base ** D and proof_left ** 4 == base ** D
assert lhs == 1 < rhs
assert repaired ** 4 == F(3, 4) ** D and repaired < lhs
assert proof_left > proof_right == 1
print('Section 3.1: discount', gamma, 'scores', score)
print(f'Eq. (6): I = {log(lhs)/D:g}, RHS = log({base})/8 = {log(rhs)/D:.6f}')
print(f'Eq. (22), p. 20: log({base})/4 = {log(proof_left)/D:.7f} > {log(proof_right)/D:g}')
print(f'Repair: RHS = log(3/4)/4 = {log(repaired)/D:.6f} < I = {log(lhs)/D:g}')
print('OK')
