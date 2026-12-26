from fractions import Fraction as Q

# Constant deterministic kernels are represented by their next states.
P, Pbar, Pstar = Q(0), Q(1), Q(0)
gamma = Q(1, 2)
p = 1
assert 0 < gamma < 1 and p >= 1


def reward(x):
    return x * (1 - x)


def encode(x):
    return x / 2


def decode(s):
    return s  # location of the Dirac mass


# Affine maps: endpoints give the range and the absolute slope.
for f in (encode, decode):
    assert 0 <= f(Q(0)) <= f(Q(1)) <= 1
LE, LD = (abs(f(Q(1)) - f(Q(0))) for f in (encode, decode))
assert LE == Q(1, 2) and LD == 1
# The affine derivative changes sign from positive to negative.
d0, d1 = (1 - 2*x for x in (Q(0), Q(1)))
peak = -d0 / (d1 - d0)
assert d0 > 0 > d1 and max(abs(d0), abs(d1)) == 1
assert min(reward(Q(0)), reward(Q(1))) == 0 and reward(peak) == Q(1, 4)

original = P, Pbar
transformed = tuple(decode(encode(z)) for z in original)
assert all(0 <= z <= 1 for z in (*original, *transformed, Pstar))
assert transformed == (0, Q(1, 2))

# Each law is a point mass at reward(x) + offset. The common term
# cancels for every x, so the absolute difference is also the supremum.
def offset(z):
    return gamma * reward(z) / (1 - gamma)


def backup(c):
    return gamma * (reward(Pstar) + c)


def distance(a, b):
    return abs(a - b)


before = tuple(map(offset, original))
after = tuple(map(offset, transformed))
updated = tuple(map(backup, after))
assert before == (0, 0) and after == (0, Q(1, 4))
base = distance(*before)
mid = distance(*after)
assert mid > LE * LD * base
lhs = distance(*updated)
rhs = gamma * LE * LD * base
assert lhs == gamma * mid == Q(1, 8) and rhs == 0 and lhs > rhs
assert distance(*map(backup, before)) <= gamma * base
print('p, gamma, LE, LD, Rmax:', p, gamma, LE, LD, reward(peak))
print('Theorem 3.5 (p. 5):', lhs, '>', rhs)
print('Proof (p. 16), before Bellman backup:', mid, '>', LE * LD * base)
print('OK')
