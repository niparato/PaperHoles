from fractions import Fraction as F
from itertools import product
from math import isqrt

u = (F(3, 5), F(4, 5), F(0))
v = (F(3, 5), F(-4, 5), F(0))
def dot(a, b):
    return sum(x*y for x, y in zip(a, b))
def add(a, b):
    return tuple(x+y for x, y in zip(a, b))
def scale(s, a):
    return tuple(s*x for x in a)
def root(q):
    a, b = isqrt(q.numerator), isqrt(q.denominator)
    assert a*a == q.numerator and b*b == q.denominator
    return F(a, b)
def norm(a):
    return root(dot(a, a))
def unit(a):
    return scale(1/norm(a), a)

p, kappa, L = 1, 1, 1
f = lambda t: 1+t
radius, half_length = F(2), F(3, 2)
assert p >= 1 and kappa > 0 and L >= 1 and f(0) > 0 and f(1) > f(0)
assert norm(u) == norm(v) == 1 and half_length < radius
assert (u[0], -u[1], u[2]) == v
assert norm(add(u, v)) > 0 and norm(add(u, scale(-1, v))) > 0
centers = []
for s, t in product((-1, 1), repeat=2):
    a, b = scale(s, u), scale(t, v)
    centers.extend([unit(add(a, b)), unit(add(a, scale(-1, b)))])
mean = tuple(sum(c[i] for c in centers)/len(centers) for i in range(3))
assert mean == (0, 0, 0)
# Uniform interval of length 2h: integrate its triangular difference density.
mean_difference = 2*half_length/3
assert mean_difference == 1
# E|theta.w| = ||w||/2 on the uniform two-sphere.
value = mean_difference * (norm(add(u, v)) + norm(add(u, scale(-1, v))) - norm(u) - norm(v))/2
assert value > 0 and value == F(2, 5)
weight = f(value)/f(value)
assert weight == 1 and weight*value == value
scale_u, scale_v = abs(dot(u, u)), abs(dot(u, v))
projected = mean_difference * abs(scale_u-scale_v)
assert scale_u == 1 and scale_v == F(7, 25) and projected == F(18, 25)
print('norms:', norm(add(u, v)), norm(add(u, scale(-1, v))))
print('GW at theta=u:', scale_v, projected, 'rather than 0')
print('RASGW = IWRASGW:', value)
print('OK')
