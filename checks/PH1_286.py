from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

fac = range(5)
users = range(5, 8)
n = 8
inf = 10**6
d = [[0 if i == j else inf for j in range(n)] for i in range(n)]
for i in range(3):
    for a, b, w in ((0, 5+i, 10), (5+i, 1+i, 10)):
        d[a][b] = d[b][a] = w
d[0][4] = d[4][0] = 30
for k in range(n):
    for i in range(n):
        for j in range(n):
            d[i][j] = min(d[i][j], d[i][k] + d[k][j])
assert all(d[i][j] > 0 for i in range(n) for j in range(n) if i != j)
assert all(d[i][j] == d[j][i] and d[i][j] <= d[i][k] + d[k][j] for i in range(n) for j in range(n) for k in range(n))
costs = [Q(20), Q(1), Q(1), Q(1), Q(1)]
prediction = costs[:]
eps = Q(1, 2)
assert 0 < eps <= 2 and prediction == costs and min(costs) >= 0
sets = [frozenset(s) for size in range(1, 6) for s in combinations(fac, size)]
def connection(s):
    return sum(min(d[u][f] for f in s) for u in users)
def cost(s):
    return sum(costs[f] for f in s) + connection(s)
opt = min(sets, key=cost)
assert opt == frozenset((1, 2, 3)) and sum(cost(s) == cost(opt) for s in sets) == 1
frugal = min((s for s in sets if s.isdisjoint(opt)), key=cost)
assert frugal == frozenset((0,))
assert min(sets, key=cost) == opt
payments = []
for l in sorted(opt):
    without = min(cost(s) for s in sets if l not in s)
    other = min(cost(s) - costs[l] for s in sets if l in s and s != opt)
    predicted_intercept = cost(opt) - costs[l]
    threshold = without - other
    assert without == 50 and other == 33 and predicted_intercept == 32
    assert threshold > 1 and predicted_intercept + 4*threshold > without
    assert all((cost(s) - costs[l] >= other) for s in sets if l in s and s != opt)
    payments.append(threshold)
assert connection(opt) == 30
ratio = (sum(payments) + connection(opt)) / cost(frugal)
assert ratio == Q(81, 50) and ratio > 1 + eps
l = 1
assigned = [u for u in users if min(opt, key=lambda f: d[u][f]) == l]
O = {0}
lhs = Q(2, 1)/eps * payments[0] + sum(d[u][l] for u in assigned)
rhs = sum(costs[f] for f in O - opt) + sum(min(d[u][f] for f in O) for u in assigned)
assert lhs == 78 > rhs == 30
print('10 30 20 33 50')
print('32 4 33 50 17 17 17 30')
print(f'{sum(payments) + connection(opt)} {ratio} {float(ratio):.2f}')
print(f'{1+eps} {float(1+eps):.1f} {ratio-(1+eps)} {float(ratio-(1+eps)):.2f}')
print(f'{lhs} {rhs}')

# The repair: overbids of a predicted winner are scaled in every set that contains it.
def subsets(m):
    return [frozenset(s) for size in range(1, m+1) for s in combinations(range(m), size)]
def value(d, m, weight, o, s):
    """Opening plus connection cost of s; facilities are 0..m-1, and user m+i counts weight[i] times."""
    return sum(o[f] for f in s) + sum(w * min(d[m+i][f] for f in s) for i, w in enumerate(weight))
def benchmark(d, m, weight, o):
    """OPT and F (None if OPT leaves no facility)."""
    opt = min(subsets(m), key=lambda s: value(d, m, weight, o, s))
    return opt, min((s for s in subsets(m) if not s & opt), key=lambda s: value(d, m, weight, o, s), default=None)
def auction(d, m, weight, o, predicted, eps, rule):
    """Payments plus connection cost at truthful bids under 'Auction 1', 'Appendix F' or 'corrected'."""
    sets = subsets(m)
    hat = min(sets, key=lambda s: value(d, m, weight, predicted, s))
    if rule == 'Appendix F':
        sets = [s for s in sets if s == hat or not s >= hat]
    def scales(l, s):
        return l in hat if rule == 'corrected' else s == hat
    def opening(l, s):
        return 2/eps * o[l] if scales(l, s) and o[l] > predicted[l] else o[l]
    modified = {s: value(d, m, weight, [opening(l, s) for l in range(m)], s) for s in sets}
    chosen = min(sets, key=modified.get)
    total = value(d, m, weight, [0]*m, chosen)
    for l in chosen:
        without = min(modified[s] for s in sets if l not in s)
        bids = []
        for s in sets:
            if l in s:
                room = without - modified[s] + opening(l, s)  # s beats all sets without l up to this modified cost of l
                bids.append(max(min(room, predicted[l]), eps/2 * room) if scales(l, s) else room)
        total += max(bids)
    return total
assert auction(d, 5, [1]*3, costs, costs, eps, 'Auction 1') == 81
first = auction(d, 5, [1]*3, costs, costs, eps, 'corrected')
assert first <= (1+eps) * cost(frugal)

# Excluding only the supersets of the predicted optimum is not enough. Six branches as above, winners of cost 0, and
# facility 7 of cost 0 at distance 1 from facility 1 with one user at facility 7: it saves only 1.
e = [[0 if i == j else inf for j in range(15)] for i in range(15)]
for i in range(6):
    for a, b, w in ((0, 8+i, 10), (8+i, 1+i, 10)):
        e[a][b] = e[b][a] = w
e[1][7] = e[7][1] = 1
e[7][14] = e[14][7] = 0
def shortest(d):
    for k, i, j in product(range(len(d)), repeat=3):
        d[i][j] = min(d[i][j], d[i][k] + d[k][j])
shortest(e)
o = [Q(20)] + [Q(0)]*7
winners, F = benchmark(e, 8, [1]*7, o)
second = value(e, 8, [1]*7, o, F)
assert winners == frozenset(range(1, 8)) and F == frozenset((0,))
appendix = auction(e, 8, [1]*7, o, o, eps, 'Appendix F')
corrected = auction(e, 8, [1]*7, o, o, eps, 'corrected')
assert appendix > (1+eps) * second >= corrected

# Each step of the argument, in exact arithmetic on small random instances.
def near(d, x, s):
    return min((d[x][f] for f in s), default=inf)
def w_G(d, u, s, g):
    return min(3 * near(d, u, g), sorted([d[u][f] for f in s] + [inf])[1])
def rerouted(d, u, s, g):
    """What user u adds to the bound if each l in s in turn is replaced by all h in g whose closest facility in s is l."""
    home = {h: min(s, key=lambda l: d[h][l]) for h in g}
    own = near(d, u, s)
    return own + sum(near(d, u, s - {l} | {h for h in g if home[h] == l}) - own for l in s)
def averaged(d, u, s, F, opt, kappa):
    """Left side of the displayed inequality; the average over theta is a finite sum."""
    psi = {}
    for h in (F | opt) - s:
        a, b = near(d, h, s & F), near(d, h, s & opt)
        psi[h] = Q(a, a+b) if a+b else Q(0)
    cuts = sorted({Q(0), Q(1), *psi.values()})
    total = 3 * (near(d, u, F | opt) - near(d, u, opt))
    for low, high in zip(cuts, cuts[1:]):  # G does not change for theta in (low, high]
        g = {h for h in psi if (psi[h] >= high) == (h in F)}
        total += (high-low) * (w_G(d, u, s, g) + kappa * (near(d, u, (F | opt) - g) - near(d, u, opt)))
    return total
rng = Random(1)
steps = instances = 0
while instances < 2000:
    m, k = rng.randint(2, 5), rng.randint(1, 3)
    lengths = rng.choice(((0, 1, 2, 5, 10), (1, 2, 3), (1, 10, 100)))
    r = [[0]*(m+k) for _ in range(m+k)]
    for i, j in combinations(range(m+k), 2):
        r[i][j] = r[j][i] = rng.choice(lengths)
    shortest(r)
    weight = [rng.choice((1, 2, 5, 20)) for _ in range(k)]
    o = [Q(rng.choice((0, 1, 2, 5, 20, 100))) for _ in range(m)]
    opt, F = benchmark(r, m, weight, o)
    if F is None:
        continue
    instances += 1
    bound = value(r, m, weight, o, F)
    for eps in (Q(1, 10), Q(1, 2), Q(2)):
        assert auction(r, m, weight, o, o, eps, 'corrected') <= (1+eps) * bound
        wrong = [rng.choice((0, c, 1000)) for c in o]
        assert auction(r, m, weight, o, wrong, eps, 'corrected') <= max(5, 3 + 2/eps) * bound
    for s in subsets(m):
        g = {h for h in range(m) if h not in s and rng.random() < 0.7}
        for u in range(m, m+k):
            if g:
                assert rerouted(r, u, s, g) <= w_G(r, u, s, g)
            if s & F and s & opt:
                for kappa in (2, 4, 20):
                    assert averaged(r, u, s, F, opt, kappa) <= (kappa+3) * near(r, u, F)
                    steps += 1
print(f'corrected auction: {first} against {cost(frugal)} and {corrected} against {second}')
print(f'Appendix F: {appendix} against {second}, ratio {float(appendix/second):.2f}')
print(f'random tests: {instances} instances, {steps} averages')
print('OK')
