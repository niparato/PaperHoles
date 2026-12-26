from itertools import product

A = (1,) * 8
B = (3, 3, 2, 2, 2, 3, 2, 3)
a, b = 2, 3
assert len(A) == len(B) and set(A) <= {0, 1}
assert 0 < a <= b and set(B) == {a, b}
assert all(x > 0 and y > 0 for x, y in zip(A, B))  # NW forbids discards


def bundle(values, history, agent):
    return tuple(v for v, owner in zip(values, history) if owner == agent)


def mms(values):
    total = sum(values)
    sums = (sum(bundle(values, h, 'A')) for h in product('AB', repeat=len(values)))
    return max(min(s, total - s) for s in sums)


rounds = range(1, len(B) + 1)
ma = tuple(mms(A[:k]) for k in rounds)
mb = tuple(mms(B[:k]) for k in rounds)
assert ma == tuple(k // 2 for k in rounds)
assert mb == (0, 3, 3, 5, 6, 7, 8, 10)
print('MMS:', ma, mb)
assert sorted(B) == sorted((3, 3, 2, 2) * 2)
assert sum(B) == 2 * mb[-1]

histories = ['']
run = ''
for k in rounds:
    # Extend only histories meeting both shares in all earlier rounds.
    candidates = [h + owner for h in histories for owner in 'AB']
    candidates = [h for h in candidates if sum(bundle(A, h, 'A')) >= ma[k-1]]
    if k in (6, 8):
        assert {h[-1] for h in candidates} == {'A'}
    if k == 8:
        assert {sum(bundle(B, h, 'B')) for h in candidates} == {9}
    histories = [h for h in candidates if sum(bundle(B, h, 'B')) >= mb[k-1]]
    if k in (2, 5, 7):
        expected = {2: (3,), 5: (3, 2, 2), 7: (3, 2, 2, 2)}[k]
        assert {bundle(B, h, 'B') for h in histories} == {expected}
    if k == 7:
        assert {h[-1] for h in histories} == {'B'}

    # Algorithm 3 compares bundles using A's valuation in both branches.
    own, other = (sum(bundle(A, run, i)) for i in 'AB')
    if A[k-1] == 0:
        run += 'B'
    elif B[k-1] == b:
        run += 'B' if other <= own else 'A'
    else:
        run += 'A' if other > own else 'B'
    for values, i, j in ((A, 'A', 'B'), (B, 'B', 'A')):
        rival = bundle(values, run, j)
        assert sum(bundle(values, run, i)) >= sum(rival) - max(rival, default=0)
    assert (run in histories) == (k < len(B))
    print(k, run, 'B gets', bundle(B, run, 'B'), 'feasible histories:', len(histories))

assert not histories and run == 'BABABABA'
x, y = (bundle(B, run, i) for i in 'AB')
assert sum(x) == 11 and sum(x) - max(x) == 8
assert sum(y) == 9 and mb[-1] - sum(y) == 1
print('EF1:', sum(x), '-', max(x), '=', sum(x)-max(x), '<=', sum(y), '< MMS:', mb[-1])
print('OK')
