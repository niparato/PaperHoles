from fractions import Fraction as F
from itertools import product

V = V1 = {0, 1}
V2, chance, P = set(), set(), {}
weights = {edge: F(0) for edge in product(V, repeat=2)}
succ = {v: {y for x, y in weights if x == v} for v in V}
assert V1 | V2 | chance == V and len(V1) + len(V2) + len(chance) == len(V)
assert P.keys() == chance and not chance and not V2
assert all(succ[v] == V for v in V)
assert all(isinstance(w, F) and w == 0 for w in weights.values())


def payoff(reciprocal):
    return 1 - reciprocal


# On periodic tails x = 1/h lies in (0,1]. The affine payoff has its
# supremum at the excluded endpoint x=0. Other plays pay zero.
other = F(0)
minimum = min(other, payoff(F(1)))
supremum = payoff(F(0))
assert payoff(F(1)) < supremum and other < supremum
W = 1
assert -W <= minimum and supremum <= W
for v in V:
    for h in range(1, 65):
        block = (0,) * (h - 1) + (1,)
        path = (v,) + block * 2
        assert all(e in weights for e in zip(path, path[1:]))
        period = next(d for d in range(1, len(block) + 1)
                      if block[d:] + block[:d] == block)
        assert period == h
        value = payoff(F(1, period))
        assert minimum <= value < supremum and supremum - value == F(1, h)

s = {v: supremum for v in V}
den = max(x.denominator for x in s.values())
eps = F(1, den ** 2)
r = {v: F(0) for v in V}
assert den == 1 and all(x.denominator <= den for x in r.values())
assert all(r[v] == max(r[u] for u in succ[v]) for v in V1)
classes = [{v for v in V if r[v] == x} for x in set(r.values())]
assert classes == [V]
for C in classes:
    boundary = {v for v in C & chance if succ[v] - C}
    assert not boundary
    for player in (V1, V2):
        # Positive reachability in a game with only Player 1 vertices.
        attractor = boundary.copy()
        while True:
            added = {v for v in C - attractor if
                     (succ[v] & attractor if v in player else succ[v] <= attractor)}
            if not added:
                break
            attractor.update(added)
        assert C - attractor == V
    for v in sorted(C):
        lo, hi = r[v] - eps, r[v] + eps
        assert lo < minimum and supremum <= hi  # supremum is excluded
        assert s[v] - r[v] == 1
        print(f'v={v}: thresholds {lo}, {hi}; s={s[v]}, r={r[v]}')

rhs = {v: r[v] + eps for v in V}
strict = all(s[v] <= rhs[v] for v in V) and any(s[v] < rhs[v] for v in V)
assert not strict and s == rhs and s != r
print(f'Theorem 7 (p. 9): W={W}, den={den}, epsilon={eps}')
print('Lemma 9 (pp. 10, 11):', tuple(s.values()), '<', tuple(rhs.values()), strict)

# Repair: for D >= 2 distinct fractions with denominators at most D are more
# than 1/D^2 apart, so only s passes. Bellman forces r_0 = r_1 = c; the
# supremum is excluded, so the tests read c - e < supremum and supremum <= c + e.
for D in range(1, 13):
    e = F(1, D ** 2)
    grid = sorted({F(p, q) for q in range(1, D + 1)
                   for p in range(-W * q, W * q + 1)})
    gap = min(b - a for a, b in zip(grid, grid[1:]))
    passing = [c for c in grid if c - e < supremum <= c + e]
    if D == 1:
        assert gap == e and passing == [0, 1]
    else:
        assert gap == F(1, D * (D - 1)) > e and passing == [1]
    if D <= 3:
        print(f'den={D}: epsilon={e}, smallest gap {gap}, passing entries',
              [str(c) for c in passing])
n, p_hat = len(V), 1  # no edge probabilities, so the largest denominator is 1
bound = 2 ** n * p_hat ** n ** 3 * den ** n
assert bound >= 2
print('Theorem 11 (p. 12): the formula gives', bound)

# Attained optimum: the same single class and traps, with a new payoff.
def reward(period):
    return F(1, 2) if period == 3 else F(3, 8)


block = (0, 0, 1)
period = next(d for d in range(1, len(block) + 1)
              if block[d:] + block[:d] == block)
assert period == 3
print('Repeated block:', ''.join(map(str, block)), 'least period:', period)
opt = reward(period)
assert -W <= reward(None) < opt <= W
den = opt.denominator
eps = F(1, den ** 2)
assert den == 2 and opt - eps == F(1, 4)
assert opt - eps < reward(None) < opt < opt + eps
for start in V:
    path = (start,) + block * 2
    assert all(e in weights for e in zip(path, path[1:]))
    periods = set()
    for policy in product(succ[0], succ[1]):
        seen = []
        v = start
        while v not in seen:
            seen.append(v)
            v = policy[v]
        cycle = len(seen) - seen.index(v)
        periods.add(cycle)
        assert opt - eps < reward(cycle) == F(3, 8) < opt
    assert periods == {1, 2}
    print(f'Corollary 10 (p. 11): v={start}, optimum={opt}, den={den}, '
          f'threshold={opt - eps}, memoryless periods={periods}, payoff={reward(cycle)}')
print('OK')
