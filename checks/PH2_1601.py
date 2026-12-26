from itertools import combinations

O = set(range(1, 6))
w = [{1}, {2}, {3, 4}, {5}]
A = [{3}, {1}, {1, 2, 3}, {4}]
B = [{1}, {2, 5}, {4}, {5}]


def allocations(remaining, sizes):
    if not sizes:
        if not remaining:
            yield ()
        return
    for c in combinations(sorted(remaining), sizes[0]):
        s = set(c)
        for tail in allocations(remaining - s, sizes[1:]):
            yield (frozenset(s),) + tail


def valid_profile(a, b):
    for i in range(4):
        assert a[i] and b[i] and O - a[i] - b[i]
        assert not a[i] & b[i]
        assert w[i] <= a[i] | b[i]


def cirp(a, b):
    valid_profile(a, b)
    all_allocations = list(allocations(O, [len(x) for x in w]))
    assert len(all_allocations) == 60
    def score(i, o):
        return 2 if o in a[i] else 1 if o in b[i] else 0
    feasible = [x for x in all_allocations if all(
        sum(score(i, p) >= score(i, o) for p in x[i]) >=
        sum(score(i, p) >= score(i, o) for p in w[i])
        for i in range(4) for o in w[i])]
    assert feasible
    promises = []
    for i in range(4):
        k = max(len(x[i] & a[i]) for x in feasible)
        promises.append(k)
        feasible = [x for x in feasible if len(x[i] & a[i]) == k]
    return promises, feasible

p, x = cirp(A, B)
a2, b2 = A.copy(), B.copy()
a2[2], b2[2] = {1, 3}, {2, 4}
q, y = cirp(a2, b2)
assert len(x) == len(y) == 1
assert x[0] == (frozenset({3}), frozenset({1}), frozenset({2, 4}), frozenset({5}))
assert y[0] == (frozenset({3}), frozenset({5}), frozenset({1, 2}), frozenset({4}))
assert y[0][2] - x[0][2] == {1} and x[0][2] - y[0][2] == {4}
assert 1 in A[2] and 4 in B[2]
assert p == [1, 1, 1, 0] and q == [1, 0, 1, 1]
assert len(x[0][2] & A[2]) == 1 and len(y[0][2] & A[2]) == 2

# The last step of the proof: the report ({1,3},{4}) against ({1,3},{2,4}).
b2[2] = {4}
r, z = cirp(a2, b2)
assert len(z) == 1 and z[0][2] == frozenset({1, 4})
assert len(z[0][2] & a2[2]) == len(y[0][2] & a2[2]) == 1
assert len(z[0][2] & A[2]) == 1

print('60 balanced allocations')
print('Promises:', tuple(p), tuple(q))
print('Outcomes: ({3},{1},{2,4},{5}) and ({3},{5},{1,2},{4})')
print('Agent 3 true attractive counts: 1 and 2')
print('Report ({1,3},{4}) gives agent 3 the bundle {1,4}: 1 object of {1,3}, 1 object of {1,2,3}')
print('Report ({1,3},{2,4}) gives agent 3 the bundle {1,2}: 1 object of {1,3}, 2 objects of {1,2,3}')
print('OK')
