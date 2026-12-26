from decimal import Decimal
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations
from math import factorial, prod


def show(*xs):
    print(*(Decimal(x.numerator) / x.denominator for x in xs))


v = dict(zip('abcd', map(F, ('1', '.01', '.005', '.0025'))))
h = dict(zip('abcd', map(F, ('4', '3', '.005', '.0025'))))
tau, p0, theta, p1, prob = map(F, ('.3887', '.5416', '.627', '.08345', '.5'))
assert 0 < tau < 1 and 0 < theta < 1 and 0 <= prob <= 1
assert min(v.values()) > 0 and len(set(v.values())) == len(set(h.values())) == 4
assert sorted(v, key=v.get, reverse=True) == sorted(h, key=h.get, reverse=True) == list('abcd')
a, b, c, d = sorted(h, key=h.get, reverse=True)
err = {i: abs(1 - h[i] / v[i]) for i in v}
assert {i for i in v if err[i] > theta} == {a, b}
assert err[c] == err[d] == 0
eps = max(err.values())
claim = max(F('.229'), (1 - eps) / (1 + eps))
cut = (1 - theta) * h[b]
assert cut > v[a]
show(*v.values(), *h.values())
show(tau, p0, theta, p1, prob)
show(*err.values(), eps, claim, cut)


def select(order, times, keep):
    secretary = False
    X = B = float('-inf')
    for i in order:
        B = max(B, v[i])
        if err[i] > theta:
            if i == a and not secretary:
                X = (1 - theta) * h[b]  # line 10
            elif i == b and X > float('-inf') and keep:
                X = (1 - theta) * h[c]
            else:
                X = float('-inf')
            secretary = True
        if not secretary and i == a and times[i] >= tau:
            return i, 21
        if secretary and times[i] > tau and v[i] >= B and v[i] >= X:
            return i, 23
    return order[-1], 24


# One representative slack: all s >= 2 give the same order regions.
s = 2
delta = F(1, s**2)
assert 0 < delta < 1 - tau
schedule = {tau: p0, tau + delta: p1, F(1): 1 - p0 - p1}
assert min(schedule.values()) > 0 and sum(schedule.values()) == 1
P = ratio = 0
for T, weight in schedule.items():
    edges = sorted({0, tau, T, 1})
    spans = list(zip(edges, edges[1:]))
    mass = success = value = 0
    for perm in permutations((b, c, d)):
        for cells in combinations_with_replacement(spans, len(perm)):
            # Uniform volume for one ordering within each interval.
            w = prod((r - l)**cells.count((l, r)) / factorial(cells.count((l, r)))
                     for l, r in spans)
            times = {a: T}
            for j, (i, (l, r)) in enumerate(zip(perm, cells), 1):
                times[i] = l + (r - l) * F(j, len(perm) + 1)
            order = sorted(times, key=times.get)
            for keep, chance in ((True, prob), (False, 1 - prob)):
                chosen, line = select(order, times, keep)
                if T == tau:
                    assert line == 24 and chosen == order[-1]
                else:
                    assert (chosen == a) == (times[b] <= tau)
                    if tau < times[b] < T:
                        assert chosen == b and line == 23
                    if times[b] > T:
                        assert order.index(a) < order.index(b) and line == 24
                mass += w * chance
                success += w * chance * (chosen == a)
                value += w * chance * v[chosen] / max(v.values())
    assert mass == 1 and success == (tau**3 if T == tau else tau)
    if T == tau + delta:
        assert success < 1
        print('Lemma 2: actual vs claimed')
        show(success, 1)
    P += weight * success
    ratio += weight * value

assert P == p0 * tau**3 + (1 - p0) * tau
other = max(v[i] for i in v if i != a) / v[a]
upper = other + (1 - other) * P
assert ratio <= upper < claim
print('Algorithm 1 lines 10, 22, 24')
show(1 - p0, P, other, 1 - other, upper, claim - upper)


def lower_integral(f, steps=20000):
    """Lower Riemann sum over (tau, 1) for a monotone f."""
    h = (1 - float(tau)) / steps
    y = [f(float(tau) + h * k) for k in range(steps + 1)]
    return h * sum(map(min, y, y[1:]))


# Repaired rule: line 22 does not test the top prediction against X.
p2 = 1 - p0 - p1
lemma2 = p1 + p2 * tau
q0, q1, q2, x, low, mid = map(float, (p0, p1, p2, tau, (1 - theta)**2, (1 - theta) / (1 + theta)))
lemma4 = [
    lower_integral(lambda t: min(q0, (q0 + q1) * x / t + q0 * low * (t - x) / t)),
    lower_integral(lambda t: min(q0 * t, (q0 + q1) * x) + q2 * x),
    lower_integral(lambda t: (q0 * (1 - (1 - x)**2) + q2 * (1 - (1 - t)**2)) * x / t),
]
# Smallest bounds of Lemmas 3, 5 and 6 in the paper (m to infinity, m = 1, m = 1).
others = [
    lower_integral(lambda t: (q0 * float(1 - prob) + q2) * x / t),
    q2 * (1 - x),
    lower_integral(lambda t: q0 * (x + (1 - t) * mid) + q2 * (x * x / t + (1 - x) * mid)),
]
assert min(lemma2, mid, *lemma4, *others) > .229
print('Repaired rule: Lemma 2, then Lemma 4 with 1, 2 and at least 3 errors above theta (rounded down)')
show(lemma2, *(F(int(10**4 * y), 10**4) for y in lemma4))
print('OK')
