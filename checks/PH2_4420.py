from fractions import Fraction as F
from math import log2

p = F(1, 128)
beta, r = F(3, 4), 1
assert 0 < p < 1 and 0 < r < 2
h = -p * log2(p) - (1-p) * log2(1-p)
# 128 h = 7 + log2((128/127)^127).
n = p.denominator
assert n == 2**7 and 1 < (1/(1-p))**(n-1) < 4
upper = F(7+2, n)
assert 0 < h < upper
print('Proposition 5.7, Lemma 5.5, Definition 5.4, Assumption 5.3')
print('Eq. (17), Definition C.1 p. 18, Lemma C.2 p. 20')
print('p =', p, 'h =', f'{h:.8f}', '<', upper, 'beta =', beta, 'r =', r)

# Each set denotes a tuple of independent Bernoulli(p) coordinates.
# All entropies and mutual informations below are in units of h.
y = {'A0', 'A1', 'A2'}
b = {'B0', 'B1', 'B2'}
z1 = {'A0', 'A1', 'B0', 'B1'}
z2 = {'A0', 'A2', 'B0', 'B2'}
x = {'A1', 'A2'}


def H(s):
    return len(s)


def I(s, t):
    return H(s) + H(t) - H(s | t)


def cost(s):
    return beta * (I(s, z1) + r * I(s, z2))


def loss(s):
    return -I(s, y) + cost(s)


def relative_loss(s):
    return -F(I(s, y), H(s | y)) + cost(s)*h


assert z1 & z2 == {'A0', 'B0'} and z1 | z2 == y | b
assert I(y, b) == 0 and H(y) == 3 and x < y and y-x == {'A0'}
for i, z in enumerate((z1, z2), 1):
    assert z & y == {'A0', f'A{i}'} and z & b == {'B0', f'B{i}'}
    assert I(y, z) == 2 and I(x, z) == 1
    assert I(y, z | x) - I(y, x) == 1
joint = H(z1) + H(z2) - I(z1, z2)
assert joint == H(z1 | z2) == 6
assert 0 < beta < 1/(3*joint*upper) < 1/((1+r)*joint*upper)
print('H(Y), I(Y;Zi), H(V1,V2), I(x;Y), I(x;Zi) in h:',
      H(y), I(y, z1), joint, I(x, y), I(x, z1))
for k in (3*joint, (1+r)*joint):
    print(f'1/({k}h) =', 1/(k*h))
assert I(x, y) == 2 and cost(y) == beta*4 and cost(x) == beta*2
assert loss(x) == -F(1, 2) < loss(y) == 0
print('loss in h: partial', loss(x), 'full lower bound', loss(y))
delta = relative_loss(x) - relative_loss(y)
assert F(I(y, y)-I(x, y), H(x | y)) == F(1, 3)
assert cost(y)-cost(x) == F(3, 2) and F(1, 3)-F(3, 2)*upper > 0
assert delta > 0 > (loss(x)-loss(y))*h
print('partial minus full: normalized', delta, 'original', (loss(x)-loss(y))*h)
assert 1-beta*(1+r) < 0
print('OK')
