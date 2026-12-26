from itertools import combinations, product


# Each row lists the indifference classes from best to worst, down to being alone.
rows = {'1': ['124', '13', '1'], '2': ['23', '124', '24', '2'],
        '3': ['13', '23', '3'], '4': ['4 24 124']}
N = ''.join(rows)


def subsets(v):
    return [''.join(c) for k in range(1, len(v) + 1) for c in combinations(v, k)]


coalitions = subsets(N)
u = {}
for i, row in rows.items():
    listed = [s for level in row for s in level.split()]
    choices = [s for s in coalitions if i in s]
    assert len(listed) == len(set(listed)) and set(listed) <= set(choices)
    score = {s: k for k, level in enumerate(reversed(row), 1) for s in level.split()}
    u[i] = r = {s: score.get(s, 0) for s in choices}
    assert set(listed) == {s for s in choices if r[s] >= r[i]}
    assert listed == sorted(listed, key=r.get, reverse=True)
    for a, b, c in product(choices, repeat=3):
        assert r[a] >= r[b] or r[b] >= r[a]
        if r[a] >= r[b] >= r[c]:
            assert r[a] >= r[c]
    print(i, row)


def top(s, v):
    return s in subsets(v) and all(u[i][s] >= u[i][t] for i in s
                                   for t in subsets(v) if i in t)


assert len(coalitions) == 15
for v in coalitions:
    first = next((s for s in ('4', '13', '23') if set(s) <= set(v)), None)
    candidates = [first] if first else list(v)
    assert all(top(s, v) for s in candidates)  # also weak top with one layer
    print(v, 'top:', *candidates)


def partitions(v):
    if not v:
        yield ()
        return
    for s in subsets(v):
        if v[0] in s:
            for rest in partitions(''.join(i for i in v if i not in s)):
                yield (s,) + rest


def block(p, i, target):
    old = {j: s for s in p for j in s}
    assert target in (*p, '') and i not in target
    joined = ''.join(sorted(target + i))
    q = [s.replace(i, '') for s in p if s != target] + [joined]
    new = {j: s for s in q for j in s}
    assert ''.join(sorted(''.join(q))) == N
    assert all((old[j] == old[k]) == (new[j] == new[k])
               for j, k in combinations(N.replace(i, ''), 2))
    assert u[i][new[i]] > u[i][old[i]]
    assert all(u[j][new[j]] >= u[j][old[j]] for j in target)
    print('|'.join(p), i, '->', target or 'alone', 'forming', joined)


parts = set(partitions(N))
ir = {p for p in parts if all(u[i][s] >= u[i][i] for s in p for i in s)}
witnesses = {'1|2|3|4': ('2', '4'), '1|24|3': ('1', '24'), '124|3': ('2', '3'),
             '1|23|4': ('3', '1'), '13|2|4': ('2', '4'), '13|24': ('1', '24')}
assert len(parts) == 15 and len(parts - ir) == 9
assert {'|'.join(p) for p in ir} == witnesses.keys()
for p in sorted(parts):
    if p in ir:
        block(p, *witnesses['|'.join(p)])
    else:
        block(p, next(i for s in p for i in s if u[i][i] > u[i][s]), '')
print(len(parts), 'blocked;', len(ir), 'IR;', len(parts - ir), 'not IR')

remaining = N
for s in ('4', '13', '2'):
    assert top(s, remaining)
    remaining = ''.join(i for i in remaining if i not in s)
assert not remaining
assert u['4']['4'] == max(u['4'].values()) == u['4']['24']
block(('13', '2', '4'), '2', '4')
print('OK')
