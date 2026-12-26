from fractions import Fraction as F
from functools import cache
from itertools import permutations, product

candidates = 'ABC'
votes = [''.join(p) for p in permutations(candidates)]
s = (2, 1, 0)
assert len(s) == len(candidates) == 3 and all(type(x) is int for x in s)
assert s[0] >= s[1] >= s[2] == 0 and s[0] > 0
uniform = (F(1, len(votes)),) * len(votes)
Pi = {uniform}
assert len(Pi) == 1 and uniform in Pi and sum(uniform) == 1
assert min(uniform) == F(1, 6) > 0
pairs = ('AB', 'BC', 'CA')
points = {v: tuple(s[v.index(a)] for a in candidates) for v in votes}
steps = {(a-1, b-1) for a, b, c in points.values() if a+b+c == 3}
assert len(steps) == len(votes)
assert steps == {(1,0), (1,-1), (0,1), (0,-1), (-1,1), (-1,0)}
assert all(sum(t[i] for t in steps) == 0 for i in range(2))
diffs = {(x-u, y-v) for x,y in steps for u,v in steps}
assert {(1,0), (0,1)} <= diffs
xx, xy, yy = (F(sum(t[i]*t[j] for t in steps), len(steps))
              for i,j in ((0,0), (0,1), (1,1)))
det = xx*yy - xy**2
assert det == F(1,3)
actual = F(-2, 2)  # local limit theorem in two dimensions
claimed = F(-3, 2)
assert actual - claimed == F(1,2) > 0
print('steps:', sorted(steps), 'det:', det)
print(f'local limit: sqrt({1/det})/(2*pi*n); ratio exponent: {actual-claimed}')


@cache
def ranked_pairs(margins):
    weights = dict(zip(pairs, margins))
    weights.update({p[::-1]: -w for p,w in zip(pairs, margins)})
    levels = sorted(set(weights.values()), reverse=True)
    orders = [permutations(p for p in weights if weights[p] == w) for w in levels]
    winners, losers = set(), set()
    for groups in product(*orders):
        locked = set()
        for group in groups:
            for a,b in group:
                if b+a in locked or any(b+c in locked and c+a in locked for c in candidates):
                    continue
                locked.add(a+b)
        winners.update(set(candidates) - {b for a,b in locked})
        losers.update(set(candidates) - {a for a,b in locked})
    assert winners and losers
    return winners, losers


def evaluate(profile):
    n = len(profile)
    margins = tuple(sum(1 if v.index(a)<v.index(b) else -1 for v in profile)
                    for a,b in pairs)
    x,y,z = margins
    scores = tuple(map(sum, zip(*(points[v] for v in profile))))
    assert tuple(2*(t-n) for t in scores) == (x-z, y-x, z-y)
    top = {a for a,t in zip(candidates,scores) if t == max(scores)}
    bottom = {a for a,t in zip(candidates,scores) if t == min(scores)}
    assert top and bottom
    _, losers = ranked_pairs(margins)
    assert all(t <= n for a,t in zip(candidates,scores) if a in losers)
    dd = bool(top & losers)
    assert dd == (scores == (n,n,n)) == (x == y == z)
    rows = tuple(w for m in margins for w in (m,-m))
    h0 = max(rows) <= 0
    assert h0 == (x == y == z == 0)
    return dd, h0, margins, rows


print('Appendix D.5, p. 17')
p1 = ('ABC','BCA','CAB')
dd, h0, margins, rows = evaluate(p1)
assert dd and margins == (1,1,1) and 0 <= margins[0] <= F(len(p1),3) and not h0
print('P1:', margins, 'H0 rows:', rows, 'in H0:', h0)
for n, expected in [(2,F(1,6)), (3,F(1,18)), (4,F(5,72))]:
    results = [evaluate(p) for p in product(votes, repeat=n)]
    prob = F(sum(r[0] for r in results), len(results))
    assert prob == expected
    count = sum(r[1] for r in results)
    if n == 3:
        assert count == 0
    print(n, 'DD:', prob, 'H0 count:', count)

# Repair: x = y and y = z as linear equations in the vote counts of the six orders, and the conditions of Theorem 1 (p. 5)
x, y, z = ([1 if v.index(a)<v.index(b) else -1 for v in votes] for a,b in pairs)
r, t = equations = [[p-q for p,q in zip(x,y)], [p-q for p,q in zip(y,z)]]
assert any(r[i]*t[j] != r[j]*t[i] for i in range(len(votes)) for j in range(i))  # independent
dim = len(votes) - len(equations)
exponent = F(dim - len(votes), 2)
assert dim == 4 and exponent == -1
# P0 has 2 votes and P1 has 3, so copies of them make a profile with n votes for every n >= 2
p0 = ('ABC','CBA')
for counts in (uniform, [p0.count(v) for v in votes], [p1.count(v) for v in votes]):
    assert all(sum(c*k for c,k in zip(row,counts)) == 0 for row in equations)
print('Repair: cone dimension', dim, 'of', len(votes), 'exponent of n:', exponent)
print('OK')
