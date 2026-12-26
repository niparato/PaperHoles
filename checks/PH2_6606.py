from fractions import Fraction as F
from itertools import product
from math import prod

bits = (0, 1)
fair = F(1, 2)
quarter = F(1, 4)
root = {0: fair, 1: fair}
tables = list(product(bits, repeat=2))
states = set(product(tables, bits, tables))


def endpoint(p):
    q = {}
    for u, v, h, k, e in product(bits, repeat=5):
        state = ((u, u ^ h), h ^ k ^ e, (v, v ^ k))
        assert state not in q
        q[state] = fair**2 * prod(r if x else 1-r for x, r in
                                 [(h, p), (k, p), (e, quarter)])
    assert set(q) == states and len(q) == 32 and min(q.values()) == F(1, 256)
    print('p, states, minimum:', p, len(q), min(q.values()))
    return q


def mass(q, a=None, b=None, y=None, h=None, k=None):
    return sum(w for (ra, rb, ry), w in q.items()
               if a in (None, ra) and b in (None, rb) and y in (None, ry)
               and h in (None, ra[0] ^ ra[1]) and k in (None, ry[0] ^ ry[1]))


def independent(q):
    return all(mass(q, a=a, y=y) == mass(q, a=a)*mass(q, y=y)
               for a, y in product(tables, repeat=2))


def check_constraints(q):
    # (9), then Definition 2 for each row of (10), order S,A,B,Y.
    for block in (root, q):
        assert sum(block.values()) == 1 and all(0 <= w <= 1 for w in block.values())
    observed = {}
    for s, a, b, y in product(bits, repeat=4):
        factor = sum(w for (ra, rb, ry), w in q.items() if (ra[s], rb, ry[s]) == (a, b, y))
        observed[s, a, b, y] = root[s]*factor
    assert len(observed) == 16 and min(observed.values()) > 0
    for s in bits:
        ps = sum(w for cell, w in observed.items() if cell[0] == s)
        assert root[s] == ps == fair
        for a, b, y in product(bits, repeat=3):
            assert observed[s, a, b, y]/ps == fair**2 * mass(q, b=b)
    return observed


left, right = [endpoint(p) for p in (quarter, 1-quarter)]
for p, q in [(quarter, left), (1-quarter, right)]:
    assert independent(q)
    for key in ('h', 'k'):
        cond = [mass(q, b=1, **{key: x})/mass(q, **{key: x}) for x in bits]
        assert set(cond) == {F(3, 8), F(5, 8)}
        print(key, 'conditional B:', *cond)
    assert mass(q, b=1) == quarter + fair*2*p*(1-p) == F(7, 16)
    print('P(B=1):', mass(q, b=1))

mid = {t: (left[t]+right[t])/2 for t in states}
assert check_constraints(left) == check_constraints(right) == check_constraints(mid)
print('Appendix B.1 p. 14: (9), (10) hold for both endpoints and midpoint')
eh, ek, ehk = mass(mid, h=1), mass(mid, k=1), mass(mid, h=1, k=1)
assert eh == ek == fair and ehk == (quarter**2 + (1-quarter)**2)/2 == F(5, 16)
assert ehk-eh*ek == F(1, 16) and not independent(mid)
print('E H, E K, E HK, product, covariance:', eh, ek, ehk, eh*ek, ehk-eh*ek)
print('OK')
