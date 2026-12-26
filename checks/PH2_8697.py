from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, log, sqrt


def G(x, s):
    return x, s


def h(x, s):
    return abs(x - s) / 2


def loss(a, y):
    return abs(a - y)


def marginal(joint, i):
    out = Counter()
    for pair, mass in joint.items():
        out[pair[i]] += mass
    return out


print('Theorem 3.1 (19), B.1 p. 13 (21)-(24), p. 14 (25)-(26); Section 3.2')
C = L = 1
Ic = log(2) / 2
joints, laws, risks, reconstructed = [], [], [], []
for p in (F(1, 16), F(15, 16)):
    joint = {((y, 2*y), 2*s): (p if s else 1-p)/2
             for y, s in product(map(F, range(2)), repeat=2)}
    assert len(joint) == 4 and min(joint.values()) > 0 and sum(joint.values()) == 1
    yc, sp = marginal(joint, 0), marginal(joint, 1)
    labels, causal = marginal(yc, 0), marginal(yc, 1)
    joints.append(joint)
    laws.append(yc)
    assert labels == {0: F(1, 2), 1: F(1, 2)}
    assert all(m == yc[a]*sp[b] for (a, b), m in joint.items())
    info = sum(m*log(m/(labels[y]*causal[x])) for (y, x), m in yc.items())
    # Z contains its second coordinate, so I(Zs;Z) = H(Zs).
    entropy = -sum(m*log(m) for m in sp.values())
    assert entropy < Ic < info == log(2)
    tv2 = mi = 0
    for s, mass in sp.items():
        cond = Counter()
        for ((y, x), b), m in joint.items():
            if b == s:
                cond[y] += m/mass
        tv2 += mass*(sum(abs(cond[y]-labels[y]) for y in labels)/2)**2
        mi += mass*sum(q*log(q/labels[y]) for y, q in cond.items())
    assert tv2 == mi/2 == 0
    risk = prime = mse = 0
    points = [(x, s) for (_, x), s in joint]
    for z, w in product(points, repeat=2):
        assert (h(*z)-h(*w))**2 <= sum((a-b)**2 for a, b in zip(z, w))
        for y in labels:
            assert abs(loss(h(*z), y)-loss(h(*w), y)) <= L*abs(h(*z)-h(*w))
    for ((y, x), s), m in joint.items():
        z = (x, s)
        mse += m*sum((a-b)**2 for a, b in zip(z, G(x, s)))
        err = loss(h(*z), y)
        assert y == x/2 and 0 <= err == s/2 <= 1
        risk += m*err
        prime += m*loss(h(*G(s, x)), y)
    assert mse == 0 and risk == prime == p
    risks.append(risk)
    reconstructed.append(prime)
    print(f'p={p}, risk={risk}, reconstructed={prime}, MI={mi}, E TV^2={tv2}, MSE={mse}')
    print(f'{entropy:.9f} < {Ic} < {info}')
assert laws[0] == laws[1]
gap = abs(reconstructed[0]-reconstructed[1])
assert gap == F(7, 8) > C*sqrt(mi)
print('Reconstructed gap:', gap, '>', C*sqrt(mi))
source, target = risks
n, delta = 32, F(1, 4)
term = sqrt(log(1/delta)/(2*n))
cut = F(1, 2)
markov = source/cut
upper = cut + F(1, 4)
assert term < upper-cut and target-upper == F(3, 16)
success = tail = 0
for k in range(n+1):
    prob = comb(n, k)*source**k*(1-source)**(n-k)
    empirical = F(k, n)
    rhs = empirical + C*sqrt(mi) + L*sqrt(mse) + term
    if empirical >= cut:
        tail += prob
    else:
        assert rhs < upper < target
    if target <= rhs:
        success += prob
assert success <= tail <= markov < 1-delta
print(f'n={n}, delta={delta}, sqrt(log({1/delta})/{2*n}) = {term:.9f}')
print(f'P(empirical >= {cut}) <= {markov}; failure >= {1-markov}')
print(f'RHS below {upper}, shortfall above {target-upper}; required success {1-delta}')
# Repair: rebuild Z from its own causal part and the spurious part of an independent target sample.
donor = marginal(joints[1], 1)
exchange, swapped = [], []
for joint in joints:
    pairs = [(y, x, s, t, m*q) for ((y, x), s), m in joint.items() for t, q in donor.items()]
    exchange.append(sum(w*sum((a-b)**2 for a, b in zip((x, s), G(x, t))) for y, x, s, t, w in pairs))
    swapped.append(sum(w*loss(h(*G(x, t)), y) for y, x, s, t, w in pairs))
assert swapped[0] == swapped[1] and exchange[0] == F(113, 32)
for r, new, e in zip(risks, swapped, exchange):
    assert abs(r-new) <= L*sqrt(e)
assert target <= source + 2*L*sqrt(max(exchange))
print(f'Repair, exchange as in (17) and step (23): E||Z-G||^2 = {exchange[0]} in the source, {exchange[1]} in the target')
print(f'risks after the exchange: {swapped[0]} = {swapped[1]}')
print('OK')
