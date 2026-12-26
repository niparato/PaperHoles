from fractions import Fraction as F
from itertools import product

H, W, C, k = 1, 2, 1, 1
X = (1, 1)
S, E, sigma = (1, 0), (0, 1), 1
assert len(X) == H * W * C and sum(s != 0 for s in S) == 1
assert tuple(s + e for s, e in zip(S, E, strict=True)) == X and sigma > 0


def cos2(t):
    # cos^2(pi*t/2) on integer arguments
    assert isinstance(t, int)
    return int(t % 2 == 0)


def f(x):
    u, v = x
    return 1 - cos2(u) * cos2(v)


def view(d):
    return tuple(a * b for a, b in zip(d, X, strict=True))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


masks = list(product((0, 1), repeat=H * W))
comp = [(d, tuple(1 - b for b in d)) for d in masks]
ind = list(product(masks, repeat=2))
assert F(1, len(comp)) == F(1, 2) ** (H * W)
assert F(1, len(ind)) == F(1, len(masks)) ** 2
assert f(X) ** 2 > 0 and dot(X, X) > 0
features = [f(view(d)) for d in masks]
assert features == [0, 1, 1, 1]
print('masks:', masks, 'features:', features)


def moments(pairs, raw=False):
    values = []
    for a, b in pairs:
        x, y = view(a), view(b)
        if raw:
            ip = F(dot(x, y), dot(X, X))
        else:
            assert 0 <= abs(f(x) - f(y)) <= 1
            ip = F(f(x) * f(y), f(X) ** 2)
        values.append(ip)
    mean = sum(values) / len(values)
    var = sum((z - mean) ** 2 for z in values) / len(values)
    print('raw' if raw else 'feature', 'IP:', *values, 'ones:', values.count(1),
          'of', len(values), 'mean:', mean, 'variance:', var)
    return values, mean, var


c, mc, vc = moments(comp)
r, mr, vr = moments(ind)
assert c == [0, 1, 1, 0] and r.count(1) == 9
assert all(z in (0, 1) for z in c + r)
assert vc == mc * (1 - mc) and vr == mr * (1 - mr)
assert mc < mr and vc > vr
print('mean deficit:', mr - mc, 'variance excess:', vc - vr)
print('Appendix A.2-A.3.1, p. 13')
raw, m, v = moments(comp, raw=True)
_, m_ind, v_ind = moments(ind, raw=True)
assert all(z == 0 for z in raw) and raw != c
assert m == v == 0 and m_ind == F(1, 4) and v <= v_ind
print('OK')
