from fractions import Fraction as F
from math import exp, log, isclose

labels = (1, 2)
data = [(1, 1), (1, 1), (2, 2), (2, 2)]  # (x, report)
prior = {j: F(1, 2) for j in labels}
lam = F(1, 10)
anchor = F(4, 5)
assert sum(prior.values()) == 1 and min(prior.values()) > 0 and lam > 0


def base(p, i, j):
    return p if i == j else 1-p


def h(i, x):
    return max(0, 1-abs(x-i))


def prob(p, r, x, i, j):
    # r = exp(phi)
    weights = {k: base(p, k, j)*r**h(k, x) for k in labels}
    assert min(weights.values()) > 0
    return weights[i]/sum(weights.values())


def joint(p, r, x, y):
    return {j: prior[j]*prob(p, r, x, y, j) for j in labels}


def posterior(p, r):
    rows = []
    for x, y in data:
        w = joint(p, r, x, y)
        rows.append({j: w[j]/sum(w.values()) for j in labels})
    return rows


def scores(p, r, q):
    Q = ell = 0
    for (x, y), row in zip(data, q):
        w = joint(p, r, x, y)
        Q += sum(row[j]*log(w[j]) for j in labels)
        ell += log(sum(w.values()))
    return Q, ell


def gradients(r, q):
    head = 0
    g = {(i, j): 0 for i in labels for j in labels}
    for (x, y), row in zip(data, q):
        for i, j in g:
            residual = row[j]*((i == y)-prob(anchor, r, x, i, j))
            head += residual*h(i, x)
            g[i, j] += residual/base(anchor, i, j)
    return head, g


ds = posterior(anchor, 1)
for j in labels:
    assert sum(base(anchor, i, j) for i in labels) == 1
    counts = [sum(row[j] for (_, y), row in zip(data, ds) if y == i) for i in labels]
    print('Stage A:', *counts)
    assert sum(counts) == len(data)*prior[j]
    assert all(c/sum(counts) == base(anchor, i, j) for i, c in zip(labels, counts))

slope, _ = gradients(1, ds)
phi = log(2)
print('Stage B:', slope, 'step:', 1/slope, 'times log 2')
assert slope == F(32, 25) and gradients(2, ds)[0] > 0
assert scores(anchor, 2, ds)[0] > scores(anchor, 1, ds)[0]
q = posterior(anchor, 2)
for (x, y), row in zip(data, q):
    a, b = [prob(anchor, 2, x, y, j) for j in (y, 3-y)]
    assert (a, b) == (F(8, 9), F(1, 3))
    assert (row[y], row[3-y]) == (F(8, 11), F(3, 11))
print('probabilities and posterior:', a, b, *q[0].values())
head, g = gradients(2, q)
assert head > 0 and 0 < phi < 1
assert (g[1, 1], g[2, 1]) == (F(-25, 99), F(100, 99))
print('Eq. (10), lambda:', lam, 'gradient:', *g.values())
old, ell = scores(anchor, 2, q)


def update(r, grad):
    for j in labels:
        assert isclose(grad[j, j], grad[1, 1]) and isclose(grad[3-j, j], grad[2, 1])
    exponent = (grad[1, 1]-grad[2, 1])/lam
    odds = anchor/(1-anchor)*exp(exponent)
    p = odds/(1+odds)
    assert 0 < p < anchor
    linear = sum(v*(base(p, i, j)-base(anchor, i, j)) for (i, j), v in grad.items())
    mid = scores(anchor, r, q)[0]
    new, observed = scores(p, r, q)
    assert linear > 0 and new < old <= mid and observed < ell
    print('exponent:', exponent, 'p:', f'{p:.8f}', 'linear gain:', f'{linear:.4f}')
    print('p. 12, Q:', f'{old:.7f}', f'{mid:.7f}', f'{new:.7f}', 'loss:', f'{old-new:.4f}')
    print('ell:', f'{ell:.7f}', f'{observed:.7f}')


update(2, g)
eta = 0.001
assert 0 < phi+eta*head < 1
r = exp(phi+eta*head)
assert scores(anchor, r, q)[0] > old
print('positive head step:', eta)
update(r, gradients(r, q)[1])
print('OK')
