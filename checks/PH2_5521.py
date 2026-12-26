from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product


# Each row has the same probability by independence of the exogenous draws.
thirds = range(3)
bits = range(2)
noise = (-Fraction(1, 4), Fraction(1, 4))
rows = []
for c, e, u, v, p, a, b in product(thirds, thirds, bits, bits, noise, noise, noise):
    fc, fe = 2*c + u, 6*(2*e + v)
    j = fc + fe
    x0 = 0
    xp = (x0, x0 + j + p)
    x = (x0, x0 + j + a, x0 + 2*j + b)
    xc = (x0, x0 + fc + a, x0 + 2*fc + b)
    assert xp[0] == x[0] == xc[0] == 0
    assert all(x[t] - xc[t] == t*fe for t in range(3))
    high, low = divmod(round(xp[1]), 6)
    env, bit_v = divmod(high, 2)
    cause, bit_u = divmod(low, 2)
    assert (cause, env, bit_u, bit_v) == (c, e, u, v)
    w = 2*((cause + env) % 3) + bit_u
    z = 6*bit_v + w
    alt = 6*bit_v + 2*cause + bit_u
    rows.append(dict(C=fc, E=fe, J=j, e=e, Z=z, W=w, V=alt, v=v, pair=(fc, fe)))


def support(key):
    return {row[key] for row in rows}


def size(key, given=None):
    # Return 2**H(key | given) exactly for equal-size uniform fibers.
    counts = defaultdict(Counter)
    for row in rows:
        counts[row.get(given)][row[key]] += 1
    sizes = set()
    for fiber in counts.values():
        assert len(set(fiber.values())) == 1
        sizes.add(len(fiber))
    assert len(sizes) == 1
    return sizes.pop()


def objective(key):
    return Fraction(size(key), size(key, 'J'))


assert size('J') == size('pair') == size('C') * size('E') == 36
assert size('pair', 'J') == size('e', 'J') == 1
assert support('W') == support('C') == set(range(6))
assert support('Z') == set(range(12))
assert size('C', 'e') == size('C') == 6
assert size('Z', 'e') == size('Z') == 12
bound = size('J', 'e')
assert objective('Z') == bound == 2*objective('C')
assert size('C', 'Z') == size('e', 'Z') == 3
assert size('V', 'e') == size('V') == objective('V') == bound and size('C', 'V') == 1
assert size('v', 'Z') == 1 and size('E', 'Z') == 3 < size('E')
assert size('W', 'E') == objective('W') == size('C')
assert size('C', 'W') == 3 and size('E', 'W') == 6
joint = size('pair', 'W')
split = size('C', 'W') * size('E', 'W')
assert joint == 6 < split
assert size('Z', 'C') > 1 and size('W', 'C') > 1
print('Theorem 3.1; C.2 p. 19; Eq. (10)')
assert support('J') == set(range(36))
print('J maximum:', max(support('J')), 'noise magnitude:', noise[1])
print('I(Z;J) = log_2', objective('Z'), 'I(C;J) = log_2', objective('C'), 'gap = log_2', bound/objective('C'))
print('H(C|Z) = log_2', size('C', 'Z'), 'H(E) = log_2', size('E'), 'H(E|Z) = log_2', size('E', 'Z'))
print('V = 6v+C: I(V;J) = log_2', objective('V'), 'H(C|V) = log_2', size('C', 'V'))
print('I(W;J) = log_2', objective('W'), 'joint vs split: log_2', joint, 'vs log_2', split)
print('OK')
