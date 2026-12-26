from fractions import Fraction as F
from itertools import combinations

N = frozenset('ABC')
sets = [frozenset(c) for n in range(1, 4) for c in combinations(N, n)]
value = lambda s: 2 if len(s) >= 2 else 0
parts = [tuple(s for i, s in enumerate(sets) if mask & (1 << i))
         for mask in range(1 << len(sets))]
parts = [p for p in parts if sum(map(len, p)) == len(set().union(*p))]
assert all(sum(value(s) for s in p) <= 2 for p in parts)
assert all(sum(1 for s in p if len(s) >= 2) <= 1 for p in parts)
assert all(value(s) + value(t) <= value(s | t) for s in sets + [frozenset()]
           for t in sets + [frozenset()] if not s & t)
# All graph arcs go from each nonsingleton directly to its singleton elements.
arcs = [(s, frozenset([j])) for s in sets if len(s) >= 2 for j in s]
assert all(t < s for s, t in arcs)
assert all(all((s, frozenset([j])) in arcs for j in s) for s in sets if len(s) >= 2)
# Every feasible partition uses at most the first (zero-cost) step at each node.
usage = lambda p, s: sum(t == s or (t, s) in arcs for t in p)
assert all(usage(p, s) <= 1 for p in parts for s in sets)
buyer_utility = lambda p: max([0] + [value(s) for s in p]) - sum(value(s) for s in p)
assert max(buyer_utility(p) for p in parts) == 0
ab = frozenset('AB')
allocation = (ab,)
assert buyer_utility(allocation) == buyer_utility(()) == 0
seller_profit = lambda p: sum(value(s) for s in p)
assert seller_profit(allocation) == max(seller_profit(p) for p in parts) == 2
assert max(sum(value(s) for s in p) for p in parts) == 2
# Fractional assignment, and the characteristic map from the graph.
pairs = [s for s in sets if len(s) == 2]
y = {s: F(1) if len(s) == 1 else F(1, 2) if len(s) == 2 else F(0) for s in sets}
k = {s: y[s] - sum(y[t] for t, u in arcs if u == s) for s in sets}
assert all(0 <= z <= 1 for z in y.values())
assert all(k[s] == (F(1, 2) if s in pairs else 0) for s in sets)
assert all(k[s] >= 0 for s in sets)
x = {(s, buyer): F(1, 2) if s == pairs[buyer] else F(0)
     for s in sets for buyer in range(3)}
assert all(sum(x[s, buyer] for s in sets) <= 1 for buyer in range(3))
assert all(sum(x[s, buyer] for buyer in range(3)) <= k[s] for s in sets)
frac = sum(value(s) * x[s, buyer] for s in sets for buyer in range(3))
# Dual certificate: singleton prices 1, other prices equal size; d=psi positive part.
p = {s: len(s) for s in sets}
psi = {s: p[s] - sum(p[u] for t, u in arcs if t == s) for s in sets}
d = {s: max(0, psi[s]) for s in sets}
assert all(p[s] >= value(s) for s in sets)
assert all(d[s] >= psi[s] for s in sets)
assert frac == sum(d.values()) == 3
# Equilibrium prices yield an independent-step dual cost larger than equilibrium welfare.
pe = {s: value(s) for s in sets}
psie = {s: pe[s] - sum(pe[u] for t, u in arcs if t == s) for s in sets}
assert all(psie[s] == (2 if len(s) >= 2 else 0) for s in sets)
assert sum(max(0, z) for z in psie.values()) == 8
assert sum(k[s] for s in sets if len(s) >= 2) == F(3, 2)
print('Proposition 4 (p. 15); proof (p. 32)')
print('SWP = 2, SWLP = 3, gap = 1')
print('fractional package total = 3/2; valid bound = 1')
print('OK')
