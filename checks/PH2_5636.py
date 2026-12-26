from fractions import Fraction as F
from itertools import product
from math import comb, exp

M, n, d, R = 1, 10, 1, 9999
alpha = F(5, 100)
assert M > 0 and 1 <= d <= n and R > 0
V = range(n)
edges = [(i, i+1) for i in range(0, n, 2)]
assert len(set(sum(edges, ()))) == 2*len(edges) == n


def graph(bits):
    A = [[int(i != j) for j in V] for i in V]
    for (i, j), bit in zip(edges, bits):
        A[i][j] = A[j][i] = bit
    return A


# Uniform independent bits for the unordered edges, twice independently.
graphs = [graph(bits) for bits in product((0, 1), repeat=len(edges))]
assert len({str(A) for A in graphs}) == 2**len(edges)
for i, j in product(V, repeat=2):
    p = F(1, 2) if tuple(sorted((i, j))) in edges else int(i != j)
    assert 0 <= p <= 1 and F(sum(A[i][j] for A in graphs), len(graphs)) == p
    assert all(A[i][j] == A[j][i] in (0, 1) for A in graphs)

counts = [0]*(len(edges)+1)
worst = F(0)
before = after = 0
for A, B in product(graphs, repeat=2):
    C = [a+b for a, b in zip(A, B)]
    assert all(sum(x*y for x, y in zip(a, b)) > 0 for a, b in product(C, repeat=2))
    # Perron positivity: with at most one nonzero coefficient per row,
    # these are the exact signs of (A-B)u/sqrt(sigma).
    signs = []
    for a, b in zip(A, B):
        diff = [x-y for x, y in zip(a, b)]
        assert sum(map(abs, diff)) <= 1
        signs.append(sum(diff))
    assert all(signs[i] == signs[j] for i, j in edges)
    k = sum(A[i][j] != B[i][j] for i, j in edges)
    active = [s for s in signs if s]
    assert len(active) == 2*k
    before += signs[0]*signs[1] < 0
    after += sum(x*y*signs[0]*signs[1] < 0 for x, y in product((-1, 1), repeat=2))
    if k >= 3 and len(set(active)) == 1:
        counts[k] += 1
        # Equality in the triangle inequality, including all ties.
        hits = sum(len({s*f for s, f in zip(active, flips)}) == 1
                   for flips in product((-1, 1), repeat=len(active)))
        q = F(hits, 2**len(active))
        assert q == F(2, 2**(2*k))
        worst = max(worst, q)

pairs = len(graphs)**2
before, after = F(before, pairs), F(after, 4*pairs)
assert before == 0 and after == F(1, 4)
print('Appendix A.2 p. 13: opposite signs before/after', before, after)
prob = F(sum(counts), pairs)
assert prob == sum(F(comb(5, k)*2, 2**(5+k)) for k in range(3, 6)) == F(51, 512)
assert worst == F(1, 32)
# Eq. (2): add the observed statistic. First nonrejecting hit count.
cut = int(alpha*(R+1))
assert F(cut, R+1) <= alpha < F(cut+1, R+1)
assert F(cut, R) > worst
bound = float(prob)*(1-exp(float(-2*R*(F(cut, R)-worst)**2)))
assert bound > float(alpha) == cut/(R+1)
print('M, n, d, R:', M, n, d, R, 'counts:', counts, 'probability:', prob, 'max q:', worst)
print('cut:', cut, 'rank bound:', cut, '/', R+1, 'level:', float(alpha))
print(f'lower bound {bound:.8f}, excess at least {bound-float(alpha):.8f}')
print('OK')
