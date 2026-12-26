from fractions import Fraction as Q
from math import ceil

m = 100
p = Q(1, 10)
a = 1 - p
n0, n = 2, 40
r = n - n0 + 1
alpha = Q(1, 40)
rank = ceil((1 - alpha) * (r + 1))
assert 1 < n0 < n and 0 < alpha < 1 and rank == r
# Type 0 is empty. Coordinate labels in the code start at zero.
x = [(0,) * (m + 2)] + [tuple(-1 if j == k else 1 for j in range(m)) + (0, 0)
                       for k in range(m)]
w = [a] + [p / m] * m
assert sum(w) == 1 and min(w) > 0
outliers = {m}
z = (-1,) * (m + 2)


def detect(row):
    return {j for j, v in enumerate(row) if -2 * v > 1}


def predict(row):
    return min(1, max(0, sorted(row[:m])[1]))


observed = [tuple(z[j] if j in outliers else v for j, v in enumerate(row)) for row in x]
for clean, obs in zip(x, observed):
    assert len(clean) == m + 2 and clean[m:] == (0, 0)
    assert outliers <= detect(obs)
    assert detect(obs) - outliers == detect(clean) - outliers
    assert len(detect(obs) - outliers) == int(clean != x[0])
S = 1  # Clipping bounds the range; a unit change can attain the bound.
u = [0, 0] + [1] * (m - 2) + [0, 0]
v = u.copy()
v[0] = 1
assert sum(abs(i-j) for i, j in zip(u, v)) == 1 and predict(v)-predict(u) == S

# By permutation symmetry only equality of nonempty labels matters.
miss = witness = joint = population = empirical = Q(0)
for train, pt in [(0, a), (1, p)]:
    mean = x[train]  # one training row

    def residual(row, mask):
        return abs(0 - predict([mean[j] if j in mask else y for j, y in enumerate(row)]))

    odi = [residual(row, detect(row) | outliers) for row in x]
    assert odi == [0] + [1] * m
    errors = [max(abs(y-b) for y, b in zip(row, mean)) for row in x]
    tests = [(0, a), (1, p)] if not train else [(0, a), (1, w[1]), (2, p-w[1])]
    assert sum(q for _, q in tests) == 1
    for test, ps in tests:
        prob = pt * ps
        mask = detect(observed[test])
        center = residual(observed[test], mask)
        assert center == odi[test]
        f = len(mask - outliers)
        delta = S * len((mask - outliers) ^ (detect(x[test]) - outliers)) * errors[test]
        assert delta == 0
        # Group rows by PDI residual, lower/upper score and ODI residual.
        groups = {}
        for i, row in enumerate(x):
            h = residual(row, detect(row) | mask)
            b = S * errors[i] * f
            lo, hi = odi[i]-b, odi[i]+b
            assert lo <= h <= hi
            if not train and test:
                assert center == 1 and h == int(i == test)
            key = h, lo, hi, odi[i]
            groups[key] = groups.get(key, 0) + w[i]
        below = sum(q for (h, _, _, _), q in groups.items() if h < center)
        miss += prob * below**r
        if not train and test:
            witness += prob * below**r
        # Maxima and count of ones suffice for both CDFs.
        states = {(-3, -3, 0): Q(1)}
        for _ in range(r):
            nxt = {}
            for (l, u, count), mass in states.items():
                for (_, lo, hi, y), q in groups.items():
                    key = max(l, lo), max(u, hi), count+y
                    nxt[key] = nxt.get(key, 0) + mass*q
            states = nxt
        assert sum(states.values()) == 1
        for (l, u, count), mass in states.items():
            if not test:
                assert l == u
            elif not train:
                assert l == 0 and u == (2 if count else 0)
            else:
                assert l in (-1, 1) and u >= 1
            joint += prob * mass * (l < odi[test] <= u)
            for y, q in [(0, a), (1, p)]:
                if l < y <= u:
                    population += prob * mass * q
                    ones = count + odi[test]
                    empirical += prob * mass * Q(ones if y else r+1-ones, r+1)

b = 1 - w[1]
assert miss >= witness == a*p*b**r
assert joint == a*p*(1-a**r) + p*p*b**r
assert population == a*p*p*(1-a**r) + p*p*b**r
assert empirical == a*p*(r*p+1-a**r)/(r+1) + p*p*b**r
print('Definition 4.2, Theorem 4.3, Assumptions 3.1, 3.2; Theorem 5.1(1); (C.10) p. 16')
print(m, m+1, m+2, r, rank, alpha, a, p, w[1], b)
for value in (a, p, a*p, a*p*p, p*p, b, r*p):
    print(float(value))
for name, value in [('witness', witness), ('miss', miss), ('joint', joint),
                    ('population', population), ('empirical', empirical)]:
    print(name, f'{float(value):.8f}')
for gap in (population, empirical):
    assert joint > gap and witness > alpha + gap
    print('bound and minimum shortfall', f'{float(alpha+gap):.8f}', f'{float(witness-alpha-gap):.8f}')
print('OK')
