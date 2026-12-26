from collections import Counter
from fractions import Fraction as Rat
from itertools import product
from math import prod

X = (0, 1, 2, 3, 10, 11)
Z = X
n = len(X)
beta = Rat(1, 2)
assert len(set(Z)) == n and 0 < beta < 1
maps = list(product((1, 2), repeat=n))
assert len(maps) == 2**n


def assign(a, b):
    assert all(abs(x-a) != abs(x-b) for x in Z)
    return tuple(1 if abs(x-a) < abs(x-b) else 2 for x in Z)


def means(r):
    return tuple(Rat(sum(x for x, i in zip(Z, r) if i == k), r.count(k))
                 for k in (1, 2))


def distortion(r):
    centers = means(r)
    return sum((x-centers[i-1])**2 for x, i in zip(Z, r))


P = assign(2, 3)
a, b = means(P)
Q = assign(a, b)
assert P == (1, 1, 1, 2, 2, 2) and (a, b) == (1, 8)
assert Q == (1, 1, 1, 1, 2, 2) and assign(*means(Q)) == Q
assert distortion(P) == 40 > distortion(Q) == Rat(11, 2)
gap_bound = Rat((min(Z[4:])-max(Z[:4]))**2, 2)
others = [r for r in maps if len(set(r)) == 2 and r not in (Q, tuple(3-i for i in Q))]
assert min(map(distortion, others)) >= gap_bound == Rat(49, 2) > distortion(Q)
print('Theorem 3.3; E.1 p. 28 (15); E.4 p. 29 (17); p. 30 (21), (22)')
print(X, P, Q, 'boundary', float((a+b)/2), 'D', distortion(P), distortion(Q), 'bound', gap_bound)


# Represent entropy and mutual information h by exp(n*h) for the uniform batch.
def H(r):
    return Rat(n**n, prod(c**c for c in Counter(r).values()))


def conditional(y, r):
    return H(zip(y, r)) / H(r)


def info(r, y):
    return H(y) / conditional(y, r)


def score(r, t):
    # exp(n * beta.denominator * F); T(X) is deterministic given X.
    noise = conditional(t, r) / conditional(t, tuple(zip(X, r)))
    return info(r, t)**(beta.denominator-beta.numerator) / noise**beta.numerator


for r in (P, Q):
    assert r in maps and info(r, Z) == H(r)
    assert max(score(r, t) for t in maps) == score(r, r) == H(r)
assert H(P) == 2**n and H(Q) == Rat(3**6, 2**4)
ratio = info(P, Z) / info(Q, Z)
assert ratio == Rat(32, 27)**2 > 1
assert conditional(Z, Q) / conditional(Z, P) == ratio
assert conditional(P, P) == 1 < conditional(P, Q) == Rat(4**4, 3**3)
assert score(Q, P) < score(Q, Q) < score(P, P)
assert score(P, P) / score(Q, Q) == ratio
assert max(score(r, P) for r in maps) == score(P, P)
print('beta', beta, 'exp(6H)', H(P), H(Q), 'exp(3 MI drop) = exp(6 J drop)', Rat(32, 27))
print('exp(6 H(P|Q))', conditional(P, Q), 'exp(12F) Q,P; P,P; Q,Q:', score(Q, P), score(P, P), score(Q, Q))
print('OK')
