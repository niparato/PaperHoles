from decimal import Decimal as D, getcontext
from fractions import Fraction as F

getcontext().prec = 70


def dec(x):
    return D(x.numerator) / x.denominator


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def dist2(x, y):
    return sum((a-b)**2 for a, b in zip(x, y))


e1, e2 = (1, 0, 0), (0, 1, 0)
k = F(10001, 200)
inter = sum(dist2(x, y) for x in (e1, e2) for y in (e1, e2) if x != y)
assert inter == 4 and k > 0
print('Appendix C, p. 21; kappa', k, 'inter', inter)
labels = [1]*4 + [2]*12
r = F(labels.count(2), labels.count(1))
truth = labels + [1]*4
assert r == 3 and truth.count(1) < truth.count(2)
print('labeled counts', labels.count(1), labels.count(2), 'prior odds', r)
ratios = []
means = {r: [], 1: []}
for name, point in [('A', (F(9999, 10001), F(200, 10001), 0)),
                    ('B', (F(2499, 2501), 0, F(100, 2501)))]:
    print(name, *(str(t) for t in point))
    opposite = (point[0], -point[1], -point[2])
    features = [e1]*4 + [e2]*12 + [point]*2 + [opposite]*2
    outputs = []
    for i, x in enumerate(features):
        y = features[i ^ 1]  # consecutive vertices form an undirected pair
        assert dot(x, x) == 1 and truth[i] == truth[i ^ 1]
        h = tuple(max(-1, min(1, F(a+b, 2))) for a, b in zip(x, y))
        assert h == x and dot(h, h) == 1
        outputs.append(h)
    for classes in (labels, truth):
        for c, center in enumerate((e1, e2), 1):
            total = tuple(sum(t) for t in zip(*(x for x, y in zip(outputs, classes) if y == c)))
            assert dot(total, center) > 0 and dot(total, total) == dot(total, center)**2
    nodes = outputs[len(labels):]
    distances = [dist2(x, e1) for x in nodes]
    ratio = sum(distances)/inter
    ratios.append(ratio)
    print('own distances', *distances, 'ratio', ratio)
    assert len(set(distances)) == 1 and ratio == (F(4, 10001) if name == 'A' else F(4, 2501))
    margins = [k*(dot(x, e1)-dot(x, e2)) for x in nodes]
    offsets = [u-F(9999, 200) for u in margins]
    assert offsets == ([-1]*2+[1]*2 if name == 'A' else [-F(75, 2501)]*4)
    print('margin base', F(9999, 200), 'offsets', *offsets)
    for prior, values in means.items():
        entropies = []
        for m in margins:
            u = dec(m)-dec(prior).ln()
            q = (-u).exp()
            p = 1/(1+q)
            assert u > 46 and 1 > p > 1-D(-46).exp()
            entropy = -p*p.ln()-(1-p)*(1-p).ln()
            assert abs(entropy-((1+q).ln()+u*q/(1+q))) < D('1e-65')
            entropies.append(entropy)
        mean = sum(entropies)/len(nodes)
        values.append(mean)
        print('odds', prior, 'u > 46; mean', f'{mean:.5e}')
    # Appendix C, Step 4: epsilon is the wrong-class posterior.
    lhs = (1-p)*D(len(set(labels))-1).ln()
    rhs = k*ratio/2
    assert lhs == 0 < dec(rhs)
    if name == 'A':
        assert rhs == F(1, 100)
    print('lower-bound step', lhs, 'vs', rhs)
assert ratios[0] < ratios[1]
for a, b in means.values():
    assert a > b > 0
    print('difference', f'{a-b:.5e}')
print('OK')
