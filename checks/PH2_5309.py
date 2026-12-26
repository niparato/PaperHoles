from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod


X = list(product((0, 1), repeat=4))
A, B, C, U = zip(*X)
S = A
Y = tuple(a | u for a, u in zip(A, U))
Z1 = [(a, b, 0, 0) for a, b, c, u in X]
Z2 = [(a, c, 0, 0) for a, b, c, u in X]
n = len(X)
assert len(set(X)) == n == 16
assert all(sum(bit) * 2 == n for bit in (A, B, C, U))
for factor in (S, U):
    assert {y for x, y in zip(factor, Y) if not x} == {0, 1}
    assert {y for x, y in zip(factor, Y) if x} == {1}
print('Equiprobable inputs:', n)


# Keep 2^(n H) rational until the entropy terms have cancelled.
def scale(*columns):
    counts = Counter(zip(*columns, strict=True)) if columns else {(): n}
    assert sum(counts.values()) == n
    return Fraction(n**n, prod(k**k for k in counts.values()))


def bits(ratio):
    exponent = ratio.numerator.bit_length() - ratio.denominator.bit_length()
    assert ratio == Fraction(2)**exponent
    return Fraction(exponent, n)


def H(x, *given):
    return bits(scale(x, *given) / scale(*given))


def I(x, y, *given):
    return bits(scale(x, *given) * scale(y, *given)
                / (scale(*given) * scale(x, y, *given)))


alpha = (1, 1, 1)
assert min(alpha) > 0
lower = -alpha[0] * H(S)
assert H(S) == 1 and Counter(Z1) == Counter(Z2)
print('Eq. (23): lower bound', lower)
for i, (z, other, missing) in enumerate(((Z1, Z2, C), (Z2, Z1, B)), 1):
    assert tuple(v[0] for v in z) == S
    r, d, e = I(z, S), I(z, U), I(z, Y, S)
    assert r == H(S) > 0 and d == e == 0
    loss = -alpha[0]*r + alpha[1]*d + alpha[2]*e
    assert loss == lower
    print(f'Z{i}: relevance, independence, exclusion, loss:', r, d, e, loss)
    assert H(S, z) == 0 and H(z, S) == 1
    gap = H(other, z)
    assert gap == H(missing, z) == 1 and gap > 0
    print(f'Proposition 1 (p. 24): H(S|Z{i}), H(Z{i}|S):', H(S, z), H(z, S))
    print(f'Eq. (35): H(Z{3-i}|Z{i}) required 0, actual', gap)


# Repair: S itself is an instrument here, because it is independent of U.
assert I(S, S) == H(S) and I(S, U) == I(S, Y, S) == 0
print('S: relevance, independence, exclusion:', I(S, S), I(S, U), I(S, Y, S))

# With the confounder U = (B, C), S depends on U; S1 and S2 are functions of S.
S1, S2 = A, tuple(a ^ b for a, b in zip(A, B))
S, U = tuple(zip(S1, S2)), tuple(zip(B, C))
Y = tuple(map(sum, zip(S1, S2, B, C)))
assert I(S, U) > 0 and I(U, Y, S) > 0
lower = -alpha[0] * H(S, U)
print('Dependent S and U: I(S;U), I(U;Y|S), lower bound:', I(S, U), I(U, Y, S), lower)
for i, z in enumerate((S1, S2), 1):
    r, d, e = I(z, S), I(z, U), I(z, Y, S)
    loss = -alpha[0]*r + alpha[1]*d + alpha[2]*e
    assert r == H(S, U) == 1 and d == e == 0 and loss == lower
    print(f'S{i}: relevance, independence, exclusion, loss:', r, d, e, loss)
assert I(S1, S2) == 0 and H(S1) == H(S2) == 1
print('I(S1;S2):', I(S1, S2))
print('OK')
