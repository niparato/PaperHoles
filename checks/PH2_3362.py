from fractions import Fraction as F
from itertools import product

bits = (0, 1)
half, flip = F(1, 2), F(1, 4)
source = (half, half)
target = (flip, 1 - flip)
print('Theorem 3.1, Definitions 2.1 and 2.3, Appendix A.3 p. 25 (39), (42)-(43)')


def joint(q):
    # Integrate out U on intervals of constant potential outcomes.
    cuts = sorted({0, *q, 1})
    p = dict.fromkeys(product(bits, repeat=3), F(0))
    for lo, hi in zip(cuts, cuts[1:]):
        outcomes = tuple(int(hi <= threshold) for threshold in q)
        for t, b in product(bits, repeat=2):
            y = outcomes[t]
            mass = (hi - lo) * half * (flip if b else 1 - flip)
            p[t, y, y ^ b] += mass
    assert sum(p.values()) == 1 and min(p.values()) > 0
    return p


def prob(p, t=None, y=None, x=None):
    return sum(w for (i, j, k), w in p.items()
               if t in (None, i) and y in (None, j) and x in (None, k))


train, test = joint(source), joint(target)
phi = {x: x for x in bits}
assert len(set(phi.values())) == len(bits)
h = {phi[x]: prob(train, y=1, x=x) / prob(train, x=x) for x in bits}
g = {x: h[phi[x]] for x in bits}
print('Bayes predictions:', *g.values())
for p, q in [(train, source), (test, target)]:
    assert prob(p, y=1) == half
    for x in bits:
        assert prob(p, y=1, x=x) / prob(p, x=x) == g[x] == flip + x * half
        assert 0 <= g[x] <= 1
        for y in bits:
            channel = prob(p, y=y, x=x) / prob(p, y=y)
            assert channel == (flip if x != y else 1 - flip)
            for t in bits:
                assert p[t, y, x] / prob(p, t=t, y=y) == channel
    means = []
    for t in bits:
        pt = prob(p, t=t)
        assert pt == half and prob(p, t=t, y=1) / pt == q[t]
        mx = prob(p, t=t, x=1) / pt
        pred = sum(g[x] * prob(p, t=t, x=x) for x in bits) / pt
        assert mx == flip + q[t] / 2 and pred == F(3, 8) + q[t] / 4
        means.append(pred)
    print('True:', *q, 'predicted:', *means)
    if p is train:
        assert tuple(means) == q
    else:
        assert means == [F(7, 16), F(9, 16)]
        assert all(means[t] != q[t] for t in bits)
        true, predicted = q[1] - q[0], means[1] - means[0]
        assert predicted == F(1, 8) < true == half
        assert true - predicted == F(3, 8)
        print('ATE:', true, predicted, 'shortfall:', true - predicted)

for y in bits:
    lhs = sum(g[x] * prob(test, y=y, x=x) for x in bits) / prob(test, y=y)
    assert lhs == F(3, 8) + F(y, 4) != y
    print('(42):', lhs, '(43):', y)
print('OK')
