from decimal import Decimal
from fractions import Fraction as F


vertices = (1, 2, 3)
gc = {(1, 2)}
gs = {(2, 3)}
graph = gc | gs
assert gc.isdisjoint(gs) and {v for e in graph for v in e} == set(vertices)


def edge_sum(x, seen, edge):
    # One message-passing layer on the edges in `seen`, then the sum over both ends of `edge`.
    h = dict(x)
    for i, j in seen:
        h[i] += x[j]
        h[j] += x[i]
    return h[edge[0]] + h[edge[1]]


def selector(x, seen, edge):
    return edge_sum(x, seen, edge) < 9


theta = (selector,)
c = 1
n = m = 10000
delta = F(1, 10)
assert n > 0 and m > 0 and 0 < delta < 1


def observation(x1, z):
    x = {1: x1, 2: 0, 3: 4 * z}
    y = x[1] - 3  # Y = f*(G_c), no noise
    attributed_gc = tuple((edge, x[edge[0]], x[edge[1]]) for edge in gc)
    return x, y, attributed_gc


# Laws of (x_1, z) in training and at test time: x_1 has the same law in both, only z changes.
laws = tuple({(x1, z): F(1, 2) for x1 in (3, 4)} for z in (0, 1))
joint = []
for law in laws:
    assert sum(law.values()) == 1
    table = {}
    for t, p in law.items():
        _, label, key = observation(*t)
        table[key, label] = table.get((key, label), 0) + p
    joint.append(table)
# The pair (G_c, Y) has the same law in both environments, so P(Y | G_c) is the same too.
assert joint[0] == joint[1] and set(joint[0].values()) == {F(1, 2)}


def loss(rule, t, edges, seen=graph):
    x, _, _ = observation(*t)
    return sum(rule(x, seen, e) != (e in graph) for e in edges)


def constant(values):
    # The loss is the same for every possible graph, so every sample mean equals this value.
    value, = set(values)
    return value


print('Theorem 5.1, edges 12 and 23, selector of Eq. (1), Appendix F.2 p. 24')
for name, law in zip(('training', 'test'), laws):
    for t in law:
        sums = [edge_sum(observation(*t)[0], graph, e) for e in sorted(graph)]
        print(f'{name}, x_1={t[0]}: sums for edges 12 and 23 are {sums[0]} and {sums[1]}')

for rule in theta:
    samples = []
    means = []
    for law in laws:
        lc, ls, total = (constant(loss(rule, t, g) for t in law) for g in (gc, gs, graph))
        assert total == lc + ls and ls == c * len(gs) * lc
        print('Eq. (16):', ls, '=', c * len(gs) * lc)
        # The selector run on G_c and G_s separately makes no error.
        alone = [constant(loss(rule, t, g, g) for t in law) for g in (gc, gs)]
        assert alone == [0, 0]
        samples.append((lc, ls, total))
        means.append(sum(p * loss(rule, t, gc) for t, p in law.items()))

    assert samples == [(0, 0, 0), (1, 1, 2)]
    print('Eq. (17) at test time with separate inputs:', samples[1][2], '!=', sum(alone))
    core_gap, spurious_gap, sum_gap = (abs(a - b) for a, b in zip(*samples))
    deviations = sum(abs(row[0] - mu) for row, mu in zip(samples, means))
    shift = abs(means[0] - means[1])
    assert core_gap > deviations and core_gap == shift == 1 and deviations == 0
    print('Eq. (21):', core_gap, '>', deviations, 'missing term:', shift)
    ratio = 4 * len(theta) / delta
    log_term = (Decimal(ratio.numerator) / ratio.denominator).ln()
    M = sum((log_term / (2 * size)).sqrt() for size in (n, m))
    bound = 2 * (c * len(gs) + 1) * M
    assert core_gap == spurious_gap == 1 and sum_gap == 2 and bound < 1
    success = int(core_gap <= bound)  # the same for every pair of samples
    assert success < 1 - delta
    print(f'n={n}, m={m}, delta={delta}, ln({ratio}), denominator={2*n}')
    print(f'Eq. (8): gaps {core_gap}, {sum_gap}; bound {bound:.10f}; success {success} < {1-delta}')
print('OK')
