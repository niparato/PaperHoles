from fractions import Fraction as F

start = 'a'
X = {'z'}
max_states = {'a'}
chance = {'b': {'a': F(1, 2), 'w': F(1, 2)}, 'w': {'a': F(1)}, 'z': {'a': F(1)}}
r = {'a': {'b': 0, 'z': -2}, 'b': {'a': 1, 'w': -1}, 'w': {'a': 0}, 'z': {'a': 0}}
S = set(r)
assert len(S) == 4 and start in S and X < S
assert S == max_states | chance.keys() and max_states.isdisjoint(chance)
for s, edges in r.items():
    assert edges and edges.keys() <= S
    assert all(type(c) is int and abs(c) <= 2 for c in edges.values())
    if s in chance:
        p = chance[s]
        assert p.keys() == edges.keys() and sum(p.values()) == 1
        assert all(isinstance(q, F) and q > 0 for q in p.values())
    # Strong connectivity of the whole end component
    seen = {s}
    for _ in S:
        seen |= {u for v in seen for u in r[v]}
    assert seen == S
assert all(set(r[s]) == {start} and r[s][start] == 0 for s in ('w', 'z'))
fg = any(X.intersection(r[s]) for s in X)
assert not fg

# Excursions from a through b, including the forced step from w.
steps = {}
for t, p in chance['b'].items():
    gain = r[start]['b'] + r['b'][t] + (0 if t == start else r[t][start])
    steps[gain] = steps.get(gain, 0) + p
assert steps == {-1: F(1, 2), 1: F(1, 2)}
fee = r[start]['z']
target = 2
cycle = r['z'][start] + target + fee
assert cycle == 0 and fee < 0
print('Walk:', steps, 'peak:', target, 'return reward:', cycle)

# Solve the two-boundary recurrence by propagating from values 0,1
# and normalizing at the upper boundary. The infinite limit is in the text.
for L in range(1, 101):
    h = {-L: F(0), 1-L: F(1)}
    for i in range(1-L, target):
        h[i+1] = (h[i] - steps[-1]*h[i-1])/steps[1]
    assert h[0]/h[target] == F(L, L+target)

# Subtract the entry fee on each arrival at z. Check zero conditional
# drift for every action, hence also for any randomized choice or update.
for s, edges in r.items():
    laws = [chance[s]] if s in chance else [{t: F(1)} for t in edges]
    for law in laws:
        assert sum(p*(edges[t] - fee*(t in X)) for t, p in law.items()) == 0
print('Drift per unit stationary mass at z:', fee)

# Exhaust both memoryless deterministic choices from z.
returns = []
for action in r[start]:
    reachable = {start}
    for _ in S:
        reachable |= {t for s in reachable for t in ([action] if s == start else r[s])}
    if reachable & X:
        assert action == 'z'
        returns.append(r['z'][start] + r[start][action])
assert returns == [-2] and max(returns) < cycle
print('MD return rewards among returning policies:', returns)

# Apply the almost-sure walk and recurrent-class conclusions proved in en.md.
assert any(c < 0 for edges in r.values() for c in edges.values())
unrestricted = int(cycle == 0 and target > -float('inf') and 'z' in X)
# Without z even the most favorable limsup cannot help. With z the
# sign of the drift is the sign of the fee, since its frequency is positive.
without_z = fg or bool((S - {'z'}) & X)
with_z = fg or fee >= 0
finite = int(without_z or with_z)
assert unrestricted - finite == 1
print('Value:', unrestricted, 'finite-memory success:', finite)
print('OK')
