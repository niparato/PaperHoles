from fractions import Fraction as Q
from itertools import product
from math import log2, isclose

bits = (0, 1)
q = Q(1, 16)
gamma = Q(1, 2)
assert 0 <= gamma <= 1
law = []
# The two half intervals of the uniform initial state have equal length.
for half, w in product(bits, repeat=2):
    lo, hi = Q(half, 2), Q(half + 1, 2)
    s = (lo + hi) / 2
    next_s = s
    b = int(s >= Q(1, 2))
    f = int(next_s >= Q(1, 2))
    m = e = b
    z = e ^ w
    assert b == f == half and z in bits
    law.append((dict(B=b, F=f, M=m, E=e, Z=z, W=w), (hi-lo)*(q if w else 1-q)))


def p(**event):
    return sum(mass for row, mass in law if event.items() <= row.items())


def mi(xs, y):
    total = 0
    for row, mass in law:
        a = {x: row[x] for x in xs}
        b = {y: row[y]}
        total += mass * log2(p(**a, **b) / (p(**a)*p(**b)))
    return total


assert p() == 1 and all(mass > 0 for _, mass in law)
for b in bits:
    assert p(B=b) == p(M=b) == p(Z=b) == Q(1, 2)
    assert p(M=b, B=b, E=b, F=b) == p(B=b)
    for e, z, f in product(bits, repeat=3):
        assert p(E=e, B=b, M=b)/p(B=b, M=b) == p(E=e, M=b)/p(M=b)
        assert p(W=e, B=b) == p(W=e)*p(B=b)
        prob_one = q + (1-2*q)*e
        assert p(Z=z, E=e)/p(E=e) == (prob_one if z else 1-prob_one)
        assert p(F=f, Z=z, B=b)*p(B=b) == p(F=f, B=b)*p(Z=z, B=b)

lhs = mi('BF', 'M')
first = sum(mass*log2(p(E=r['E'], Z=r['Z'])/(p(E=r['E'])*p(Z=r['Z']))) for r, mass in law)
second = mi('F', 'Z')
h = -q*log2(q)-(1-q)*log2(1-q)
assert lhs == mi('B', 'M') == 1 and first == mi('E', 'Z') == second
assert isclose(first, 1-h)
rhs = first + second
assert rhs > lhs
print('Theorem 4.1 (p. 4), Appendix A.1 (p. 12)')
print('flip, match, slope numerator over 16:', p(W=1), p(W=0), (1-2*q)*q.denominator)
print('lhs, terms, rhs, excess:', lhs, first, second, f'{rhs:.6f}', f'{rhs-lhs:.6f}')
for f in bits:
    inner = Q(0)
    for r, mass in law:
        z, e = r['Z'], r['E']
        future = p(F=f, Z=z)/(p(Z=z)*p(F=f))
        encoder = p(E=e, Z=z)/(p(E=e)*p(Z=z))
        inner += mass*future*encoder
    assert inner == 2*((1-q)**2 + q**2) == Q(113, 64) and log2(inner) < lhs < rhs
    print('f, inner mean, before and after Jensen:', f, inner, log2(inner), rhs)


def cmi(x, y, c):
    total = 0
    for row, mass in law:
        a, b, g = {x: row[x]}, {y: row[y]}, {c: row[c]}
        total += mass * log2(p(**a, **b, **g)*p(**g) / (p(**a, **g)*p(**b, **g)))
    return total


# Repaired identity: I(B,F;Z) = I(E;Z) + I(F;Z|B).
assert isclose(mi('BF', 'Z'), first + cmi('F', 'Z', 'B'))
print('repair, I(B,F;Z), I(E;Z), I(F;Z|B):', mi('BF', 'Z'), first, cmi('F', 'Z', 'B'))
# Two actions: Z = (E, W) with a fair bit W, the next action is W, the state is as before.
law = [(dict(B=b, F=(w, b), M=b, E=b, Z=(b, w)), Q(1, 4)) for b, w in product(bits, repeat=2)]
lhs, first, second = mi('BF', 'M'), mi('E', 'Z'), cmi('F', 'Z', 'B')
assert lhs == 1 and first + second == mi('BF', 'Z') == 2
print('two actions, I(B,F;M), I(E;Z), I(F;Z|B):', lhs, first, second)
print('OK')
