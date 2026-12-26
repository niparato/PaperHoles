from fractions import Fraction as F
from itertools import combinations, product
from statistics import mean, pvariance

nodes = range(1, 5)
pairs = set(combinations(nodes, 2))
edges = {(1, 2), (2, 3), (3, 4), (1, 4)}
missing = pairs - edges
p = q = F(1, 2)
initial = (1,) * len(nodes)
assert edges <= pairs and 0 < p < 1 and 0 < q < 1
assert all(sum(i in e for e in edges) == 2 for i in nodes)
assert all(sum(i in e for e in missing) == 1 for i in nodes)
assert 1 - p == q == F(1, 2)
views = [set(e for e, bit in zip(sorted(pairs), bits) if bit)
         for bits in product((0, 1), repeat=len(pairs))]
assert len(set(map(frozenset, views))) == len(views) == 64
for e in pairs:
    assert F(sum(e in v for v in views), len(views)) == (1-p if e in edges else q)
print('Propositions 4.1, 4.2; Definitions 3.1, 3.2; (10), (11); pp. 13, 14, 15, 21')
print(len(views), 'views; only (2,3):', F(views.count({(2, 3)}), len(views)))


def layer(h, view, ofs):
    out = []
    for i in nodes:
        messages = {tuple(sorted((i, j))): F(h[j-1]) for j in nodes if i != j}
        extra = missing & messages.keys()
        z = q * len(extra)
        assert z > 0
        mu = sum(q * messages[e] for e in extra) / z
        total = F(0)
        for e, m in messages.items():
            if view is None:  # inference
                total += m if e in edges else (q * m if ofs else 0)
            elif e in view:
                if e in edges:
                    total += m / (1-p)
                else:
                    assert m - mu == 0
                    total += m if ofs else m - mu
        out.append(total)
    return tuple(out)


for ofs in (False, True):
    print('OFS' if ofs else 'OF')
    h = layer(initial, {(2, 3)}, ofs)
    assert h == (0, 2, 2, 0)
    first = [layer(initial, v, ofs) for v in views]
    event = [v for v, x in zip(views, first) if x == h]
    assert len(event) == (1 if ofs else 4)
    print('H1:', *map(str, h), 'count:', len(event))
    for e in edges:
        if 1 in e:
            prob = F(sum(e in v for v in event), len(event))
            assert prob == 0 != 1-p
            print(e, 'conditional vs marginal:', prob, 1-p)
    existing = mean(layer(h, v & edges, ofs)[0] for v in event)
    original = layer(h, None, False)[0]
    assert existing == 0 and original == 2
    print('Lemma B.1 application:', existing, 'vs', original)
    conditional = [layer(h, v, ofs)[0] for v in event]
    target = layer(h, None, ofs)[0]
    assert all(x == 0 for x in conditional)
    assert mean(conditional) != target == (3 if ofs else 2)
    print('conditional:', mean(conditional), 'vs', target)
    train = mean(layer(x, v, ofs)[0] for x, v in zip(first, views))
    test = layer(layer(initial, None, ofs), None, ofs)[0]
    assert train != test
    assert (train, test) == ((F(17, 2), F(25, 4)) if ofs else (6, 4))
    variances = [pvariance(layer(initial, v & {e}, ofs)[0] for v in views)
                 for e in pairs if 1 in e]
    assert sorted(variances) == [F(1, 4) if ofs else 0, 1, 1]
    assert sum(variances) == train - test
    print('variances:', *map(str, variances))
    print('unconditional:', train, 'vs', test, 'gap:', train-test)
    for x in set(first) | {initial}:
        fresh = [layer(x, v, ofs) for v in views]
        assert tuple(map(mean, zip(*fresh))) == layer(x, None, ofs)
print('OK')
