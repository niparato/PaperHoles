from fractions import Fraction as F
from itertools import product
from math import prod

print('Theorem 2.1, Section 2.3, Lemma A.1 p. 16, Theorem A.2 p. 17')
# Counts in units of k. Each class contributes N rows to each split.
points = list(product(range(2), repeat=2))
print('points:', *(''.join(map(str, x)) for x in points))
real = (4, 0, 0, 2)
n = sum(real)
train = tuple(c // 2 for c in real)
test = tuple(c - t for c, t in zip(real, train))
N = sum(train)
synthetic_sizes = (N, n - N)
assert n == 6 and train == test == (2, 0, 0, 1)
assert synthetic_sizes == (sum(train), sum(test)) == (3, 3)
print('n, N in units of k:', n, N)
R = tuple(F(c, n) for c in real)
assert all(tuple(F(c, N) for c in split) == R for split in (train, test))
D = range(2)


def mean(law):
    return tuple(sum(p*x[i] for p, x in zip(law, points)) for i in D)


m = mean(R)
Q = tuple(prod(m[i] if x[i] else 1-m[i] for i in D) for x in points)
assert min(Q) > 0 and sum(Q) == 1 and mean(Q) == m == (F(1, 3),)*2
assert R == (F(2, 3), 0, 0, F(1, 3))
assert tuple(9*p for p in Q) == (4, 2, 2, 1)
print('R:', *R, 'Q:', *Q, 'm:', *m)

# At zero, sigmoid = 1/2. The synthetic class has label 1.
half = F(1, 2)
print('AUROC floor:', float(half))
real_factor = half * half
synth_factor = half * (half - 1)
assert real_factor == -synth_factor == F(1, 4)
assert all(real_factor*r + synth_factor*q == 0 for r, q in zip(m, mean(Q)))
print('gradient factors:', real_factor, synth_factor)


def moment(law, i, j):
    return sum(p*x[i]*x[j] for p, x in zip(law, points))


mixture = [(r+q)/2 for r, q in zip(R, Q)]
H = [[half*(1-half)*moment(mixture, i, j) for j in D] for i in D]
V = [[moment(Q, i, j)-m[i]*m[j] for j in D] for i in D]
# With an intercept, centering at m decouples slopes from the constant at zero.
assert all(u == v for u, v in zip(mean(mixture), m))
centered = [[H[i][j]-m[i]*m[j]/4 for j in D] for i in D]
# Sampling without replacement: (n-N)/(n-1) tends to 1-N/n.
correction = 1-F(N, n)
assert correction == half
split_cov = [[V[i][j]+correction*(moment(R, i, j)-m[i]*m[j]) for j in D] for i in D]
for name, matrix in [('H', H), ('Cov', V), ('Centered H', centered), ('Split Cov', split_cov)]:
    (a, b), (c, d) = matrix
    assert b == c and a > 0 and a*d > b*c
    print(name, a, b, c, d)
assert [[4*v for v in row] for row in H] == [[F(1, 3), F(2, 9)], [F(2, 9), F(1, 3)]]
assert V == [[F(2, 9), 0], [0, F(2, 9)]]


def auc(a, b):
    scores = [a*x+b*y for x, y in points]
    return sum(Q[i]*R[j]*((s > t) + half*(s == t))
               for i, s in enumerate(scores) for j, t in enumerate(scores))


def c2st(A):
    return 1 - (2*max(A, half) - 1)


def sign(x):
    return (x > 0) - (x < 0)


# Opposite signs allow either dominant magnitude; equal magnitudes cover ties.
values = set()
patterns = set()
for a, b in product(range(-2, 3), repeat=2):
    A = auc(a, b)
    signs = sign(a), sign(b), sign(a+b)
    assert A-half == F(signs[0]+signs[1]-signs[2], 27)
    assert auc(-a, -b) == 1-A
    if 0 not in signs:
        patterns.add(signs)
        values.add(A)
assert len(patterns) == 6 and values == {F(25, 54), F(29, 54)}
# Central symmetry gives equal mass to the two complementary values.
expected_auc = sum(values)/len(values)
scores = [c2st(A) for A in sorted(values)]
limit = sum(scores)/len(scores)
plug_in = c2st(auc(0, 0))
assert scores == [1, F(25, 27)]
assert expected_auc == auc(0, 0) == half and plug_in == 1
assert limit == F(26, 27) < plug_in and plug_in-limit == F(1, 27)
print('AUROC:', *sorted(values), 'each with probability', half, 'mean', expected_auc)
print('C2ST:', *scores, 'limit', limit, 'at zero', plug_in, 'gap', plug_in-limit)
print('OK')
