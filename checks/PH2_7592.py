from fractions import Fraction as F

# Each row (a,b,c) represents a Z1 + b Z2 + c on independent N(0,1) inputs.
def translation(s):
    return ((1, 0, s), (0, 1, s))


base = translation(0)
minus, plus = translation(-1), translation(1)
for model in (base, minus, plus):
    (a, b, c), (d, e, f) = model
    assert b == d == 0  # only own noise, no parents
    assert a * e - b * d != 0  # continuous nondegenerate law and inverse
    if model != base:
        assert all(row != old for row, old in zip(model, base))


def moments(model):
    # E[Zi]=0, E[Zi^2]=1, E[Z1 Z2]=0 by the product input law.
    (a, b, c), (d, e, f) = model
    return c, f, a*d + b*e + c*f


w = F(1, 2)
assert 0 < w < 1


def mix(x, y):
    return tuple(w*u + (1-w)*v for u, v in zip(x, y))


left, right = moments(minus), moments(plus)
assert left == (-1, -1, 1) and right == (1, 1, 1)
x, y, xy = mix(left, right)
assert x == y == 0 and xy == 1
# Any product law with the required marginals has this cross moment.
product_xy = x*y
assert product_xy == 0 and xy - product_xy == 1
average_map = tuple(mix(u, v) for u, v in zip(minus, plus))
assert average_map == base and moments(average_map)[2] != xy
print('component moments:', left, right, 'weight:', w)
print('Eq. (22), p. 15: means and cross moment:', x, y, xy)
print('Eq. (23), p. 16: product cross moment:', product_xy, 'gap:', xy-product_xy)
print('OK')
