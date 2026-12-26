from itertools import permutations, product

N = range(3)
i, j, k = N
A = 'bxyd'  # also the tie priority
u = {'b': (0, 20, 20), 'x': (0, 24, 12), 'y': (0, 12, 24), 'd': (4, 4, 4)}
assert set(u) == set(A) and all(len(row) == len(N) and min(row) >= 0 for row in u.values())
welfare = {a: sum(u[a]) for a in A}
print('base', u, 'welfare', welfare)
assert welfare == {'b': 40, 'x': 36, 'y': 36, 'd': 12}
assert {a for a in A if welfare[a] == max(welfare.values())} == {'b'}


def winner(tops):
    return tops[0] if len(set(tops)) == 1 else 'd'


# Raising the winner can only leave a top unchanged or replace it by the winner.
for tops in product(A, repeat=len(N)):
    w = winner(tops)
    assert w in A and all(winner(p) == w for p in permutations(tops))
    assert all(winner(p) == w for p in product(*[(a, w) for a in tops]))


def state(at_b, at_other, previous=None):
    # All outgoing payments go directly to i.
    out = {'b': (0, at_b, at_b), 'x': (0, at_other, 0),
           'y': (0, 0, at_other), 'd': (0, 0, 0)}
    net, U = {}, {}
    for a, payments in out.items():
        assert payments[i] == 0 and min(payments) >= 0
        net[a] = tuple((sum(payments) if r == i else 0) - payments[r] for r in N)
        assert sum(net[a]) == 0
        U[a] = tuple(u[a][r] + net[a][r] for r in N)
    truthful = [''.join(sorted(A, key=lambda a: -U[a][r])) for r in N]
    votes = truthful.copy()
    if previous:
        old_out, _, old_votes, old_pay = previous
        if winner(tuple(v[0] for v in old_votes)) == 'b':
            votes[j:] = old_votes[j:]
    tops = ''.join(v[0] for v in votes)
    pay = U[winner(tops)]
    print('net', net, 'utilities', U, 'truthful', truthful, 'votes', votes, 'pay', pay)
    if previous:
        coalition = {r for r in N if votes[r] != truthful[r] or
                     any(out[a][r] != old_out[a][r] for a in A)}
        assert coalition == {j, k} and votes[i] == truthful[i]
        assert tops == 'bbb'
        gains = [pay[r] - old_pay[r] for r in sorted(coalition)]
        print('gains', gains)
        assert min(gains) > 0
    else:
        assert not any(sum(row) for row in out.values())
        assert tops == 'dxy' and winner(tops) == 'd'
    return out, net, votes, pay


base = state(0, 0)
initial = state(4, 8, base)
_, tau, _, pay = initial
U = {a: tuple(u[a][r] + tau[a][r] for r in N) for a in A}
assert pay == (8, 16, 16) and all(pay[r] >= U[a][r] for a in A for r in N)
assert {r for r in N if tau['b'][r] > 0} == {i}
best = max(U[a][i] for a in A if a != 'b')
nba = {a for a in A if a != 'b' and U[a][i] == best}
assert nba == {'x', 'y'} and all(tau[a][i] > 0 for a in nba)
donors = {a: {r for r in N if tau[a][r] < 0} for a in nba}
tight = {a: {r for r in donors[a] if U[a][r] == pay[r]} for a in nba}
binding = {a for a in nba if tight[a] == donors[a]}
common = {r for r in N if all(r in tight[a] for a in binding)}
print('donors', donors, 'tight', tight, 'binding', binding, 'common', common)
assert donors == tight == {'x': {j}, 'y': {k}} and binding == nba and not common
p1 = pay[i] > best
p2 = all(tau[a][i] > 0 and any(U[a][r] < pay[r] for r in donors[a]) for a in nba)
p3 = all(tau[a][i] > 0 for a in nba) and bool(common)
assert not (p1 or p2 or p3)
_, new_tau, _, new_pay = state(3, 4, initial)
assert new_pay == (6, 17, 17)
for a in 'xyd':
    assert u[a][i] + new_tau[a][i] == 4 < new_pay[i]
for r, a in [(j, 'x'), (k, 'y')]:
    assert u[a][r] + new_tau[a][r] == 20 > new_pay[r] == pay[r] + 1

# Same cuts, but j passes the 4 saved at x to k, and k passes the 4 saved at y to j.
passed = {('x', j, k): 4, ('y', k, j): 4}
U2 = {a: [u[a][r] + new_tau[a][r] for r in N] for a in A}
for (a, payer, receiver), amount in passed.items():
    U2[a][payer] -= amount
    U2[a][receiver] += amount
print('saved payments passed on', U2)
assert U2['b'] == [6, 17, 17] and U2['x'] == U2['y'] == [4, 16, 16] and U2['d'] == [4, 4, 4]
assert all(U2['b'][r] > U2[a][r] for r in N for a in 'xyd')
# The condition that replaces condition 3 fails: i receives at every alternative that ties with b.
tied = [a for a in 'xyd' if U[a][i] == pay[i]]
print('alternatives that tie with b for i', tied, 'receipts of i there', [tau[a][i] for a in tied])
assert tied == ['x', 'y'] and all(tau[a][i] > 0 for a in tied)
print('OK')
