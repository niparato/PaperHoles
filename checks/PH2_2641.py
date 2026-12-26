from fractions import Fraction
from itertools import product
from math import erf, log, log1p, pi, sqrt

X = Z = (0, 1)
points = list(product(X, Z))
F, f, c = range(3)
means = [(1, -1, 0, -1), (0, 1, 1, 0), (1, -3, 1, 1)]
# Each covariance is diagonal, in lexicographic point order.
var = [(0, 0, 0, 0), (0, 0, 0, 0), (0, 1, 0, 0)]
noise = 1
delta = Fraction(1, 10)
T = 10**6
assert 0 < delta < 1 and noise > 0 and T >= 1
for m, v in zip(means, var, strict=True):
    assert len(m) == len(v) == len(points)
    assert all(0 <= a <= 1 for a in v)
    assert all(a + noise > 0 for a in v)


def beta(t):
    return 2 * log(len(means) * len(points) * t**2 * pi**2 / (6 * delta))


width = sqrt(beta(1))
upper = [[m + width * sqrt(v) for m, v in zip(row, diag)]
         for row, diag in zip(means, var)]
lower_f = [m - width * sqrt(v) for m, v in zip(means[f], var[f])]
S = [i for i, u in enumerate(upper[c]) if u >= 0]
assert len(S) == len(points)


def responses(feasible, scores):
    result = []
    for x in X:
        choices = [i for i in feasible if points[i][0] == x]
        best = max(choices, key=scores.__getitem__)
        assert all(scores[i] < scores[best] for i in choices if i != best)
        result.append(best)
    return result


bar = responses(S, upper[f])
P = [i for i in S if upper[f][i] >= lower_f[bar[points[i][0]]]]
assert P == bar == [1, 2]
q = max(P, key=upper[F].__getitem__)
x, z = points[q]
assert (x, z) == (1, 0) and q == bar[x]
assert all(upper[F][q] > upper[F][i] for i in P if i != q)
# Diagonal kernels: zero query variance means the whole covariance
# column is zero, hence no posterior update for any tie choice.
assert all(diag[q] == 0 for diag in var)
assert all(upper[h] == list(means[h]) for h in (F, f))
print('points:', *[f'{a}{b}' for a, b in points], 'P:', [points[i] for i in P])
print(f'delta={float(delta)}, sqrt(beta_1)={width:.4f}, beta_T={beta(T)}')

j, = [i for i, v in enumerate(var[c]) if v]
threshold = -means[c][j] / sqrt(var[c][j])
assert threshold == 3 and width > threshold
fixed = [i for i, v in enumerate(var[c]) if not v and means[c][i] >= 0]
assert len(fixed) + 1 == len(points)
prob = (1 + erf(threshold / sqrt(2))) / 2
print(f'P(U < {threshold:g})={prob:.9f}, required success={float(1-delta)}')


def regrets(feasible):
    true = responses(feasible, means[f])
    opt = max(true, key=means[F].__getitem__)
    assert all(means[F][opt] > means[F][i] for i in true if i != opt)
    assert q in fixed
    return opt, (max(0, means[F][opt] - means[F][q]),
                 means[f][true[x]] - means[f][q], max(0, -means[c][q]))


opt, r = regrets(fixed)
assert points[opt] == (0, 0) and opt not in P and r == (1, 0, 0)
assert regrets(fixed + [j]) == (q, (0, 0, 0))
a, b = means[f][opt], means[f][bar[points[opt][0]]]
assert a < b and bar[points[opt][0]] not in fixed
print('Lemma C.2 (p. 14):', a, '<', b, 'regrets:', r)
# Only one coordinate can convey information. Its posterior precision
# increases by 1/noise per observation, maximized by T repetitions.
gain = [log1p(T * max(diag) / noise) / 2 for diag in var]
assert gain[F] == gain[f] == 0 < gain[c]
C = 8 / log1p(1 / noise)
bound = sqrt(4 * T * len(means) * beta(T) * C * max(gain))
R = T * max(r)
assert R > bound and prob > delta
print('C:', C, 'gamma:', gain)
print(f'T=10^6, R={R}, bound={bound:.2f}, excess={R-bound:.2f}')
print('OK')
