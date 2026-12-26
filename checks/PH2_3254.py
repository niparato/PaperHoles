from fractions import Fraction as Q
from itertools import combinations, product


def transport(a, b, w):
    return min(1, max(0, w + b - a))


def dist2(f, g):
    return sum((a - b)**2 for a, b in zip(f, g))


zero = (0, 0)
grid = [Q(i, 4) for i in range(5)]
for a, b, w in product(grid, repeat=3):
    assert transport(a, b, a) == b and 0 <= transport(a, b, w) <= 1
    m = (a + b)/2
    assert 0 <= m <= 1
    assert (w-m)**2 == ((w-a)**2 + (w-b)**2)/2 - (a-b)**2/4
    # On the interval the loss has Lipschitz constant 2 in the endpoint.
    assert abs(dist2(zero, (0, a))-dist2(zero, (0, b))) <= 2*abs(a-b)


def tree(j, x):
    cells = 2**j
    leaf = min(cells-1, max(0, x*cells // 1))
    return (0, transport(0, leaf % 2, 0))


for J in range(1, 5):
    size = 2**J
    rows = [tuple(tree(j, Q(i, size)) for j in range(1, J+1)) for i in range(size)]
    assert len(set(rows)) == size
    assert rows[0] == (zero,)*J and rows[-1] == ((0, 1),)*J
    assert all(tree(j, -1) == zero and tree(j, 1) == (0, 1) for j in range(1, J+1))
    cols = [tuple([zero]*size), *zip(*rows)]
    for f, g in combinations(cols, 2):
        assert max(dist2(a, b) for a, b in zip(f, g)) == 1
    losses = [[dist2(zero, f) for f in col] for col in cols]
    risks = [Q(sum(col), size) for col in losses]
    assert risks == [0] + [Q(1, 2)]*J
    for n in range(1, 4):
        misses = hits = 0
        second = 0
        for sample in product(range(size), repeat=n):
            emp = [Q(sum(col[i] for i in sample), n) for col in losses]
            assert min(emp) == emp[0] == 0
            hits += emp[1] == 0
            second += (emp[1]-risks[1])**2
            if 0 not in emp[1:]:
                misses += 1
                continue
            j = emp.index(0, 1)
            assert emp[j] == emp[0] and risks[j]-risks[0] == Q(1, 2)
            assert max(abs(e-r) for e, r in zip(emp, risks)) >= Q(1, 2)
            assert max(dist2(zero, f) for f in cols[j]) == 1
        p = Q(hits, size**n)
        assert p == Q(1, 2)**n and 0 < 1-p < 1
        assert Q(misses, size**n) == (1-p)**J
        assert second / size**n == Q(1, 4*n)
        print('n', n, 'J', J, 'risk', risks[1], 'hit', p, 'no hit', Q(misses, size**n))
print('OK')
