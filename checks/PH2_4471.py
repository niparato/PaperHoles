from fractions import Fraction as F
from math import log

print('Theorem 2.9; Definitions 2.6, D.10-D.12; Proposition D.14 (p. 29), (47), (49)')
c = (-F(1, 3), F(0), F(1, 3))
s = (1, 3, 8)
scale = 100
a2 = [F(k, scale**2) for k in s]
# All widths are below r. Work in u coordinates, in units of K.
r = F(1, 10)
assert all(0 < v < r*r for v in a2)
assert all(abs(x) + r < F(1, 2) for x in c)
assert all(y-x > 2*r for x, y in zip(c, c[1:]))
assert F(1, 2)**2 < 1  # upper bound for initial variance


def moment(n, h):
    # Integral of u^n (3-u^2) on [-h,h].
    if n % 2:
        return F(0)
    return 2*(3*h**(n+1)/(n+1) - h**(n+3)/(n+3))


normalizer = 1/moment(0, F(1))  # K times sum of widths
assert normalizer == F(3, 16)
peak, edge = 3, 3-1**2
rho = F(1, 2)
assert 0 < edge < peak-rho
for v in a2:
    curvature = -2/v  # derivative divided by K is curvature*(x-c_i)
    assert curvature < 0 and curvature*v < 0
level = F(11, 4)
h = F(1, 2)
assert edge < level < peak and peak-h*h == level
mass = moment(0, h)
assert mass > 0
variance = moment(2, h)/mass - (moment(1, h)/mass)**2
assert variance == F(57, 700)
b = variance/scale**2
initial = [variance*v for v in a2]
assert initial == [k*b for k in s] and all(0 < v < 1 for v in initial)
print(f'a_i = sqrt(s_i)/{scale}, K sum(a_i) = {normalizer}, level/K = {level}')
print(f'variance = {variance}, b = ({variance})/{scale**2} = {b}')

# OU: with z=exp(2t), variance is (z-1+initial)/z.
epsilon, T = b, 2
assert epsilon > 0
pairs = [(0, 1), (1, 2), (0, 2)]


def distances(z):
    m = [(z-1+v)/z for v in initial]
    return [abs(m[i]-m[j]) for i, j in pairs]


# Each gap is its positive initial value divided by z.
hits = [max(F(1), d/epsilon) for d in distances(F(1))]
assert hits == [2, 5, 7]
for k, z in enumerate(hits):
    assert z > 1 and distances(z)[k] == epsilon and log(z)/2 < T
    i, j = pairs[k]
    print(f't_{i+1}{j+1} = log({z})/2 = {log(z)/2:.5f}')
latest = max(hits[:2])
ratio = hits[2]/latest
assert ratio > 1
print(f'excess = log({ratio})/2')
x, y, w = [d/epsilon for d in distances(latest)]
assert x <= 1 and y <= 1 and 1 < w == x+y <= 2
print('gaps in threshold units:', x, y, w)
assert min(hits[2], latest) == hits[1] < hits[2]  # direct or via cluster 2
print('OK')
