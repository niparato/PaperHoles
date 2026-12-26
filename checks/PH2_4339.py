from fractions import Fraction as F


def pow2(k):
    return F(2) ** k


eps, beta, alpha, gamma, c = map(pow2, (-11, 14, -30, -12, 10))
n = 2**112
d = n - 1
assert 0 < eps < F(1, 1000)
assert beta >= (4 + eps) / eps
assert 0 < alpha < min(eps / (24 * beta), 1 / (39 * beta))
assert 0 < gamma <= eps / 2
coef = 4 * c * beta / (eps * gamma * alpha)
assert coef == 2**79
x = (1 / (beta + 1) - eps) / beta
assert 0 < 1 / (1 - x) < 1  # both printed log lower bounds are negative
k = 128
h = (n - 1).bit_length()
L, samples = coef * h, k * h
lo, mid = F(1, 4), F(1, 2)
assert L / d < lo < mid < 1
print('Theorem 2.1: eps < 1/1000; eps=2^-11 beta=2^14 alpha=2^-30 gamma=2^-12 c=2^10')
print('n=2^%d L=2^79 * %d sample=128 * %d' % (h, h, h))
print('L/d =', L / d, 'x =', x)

# Rebuild sizes of Appendix B for insertions from the empty graph: the next
# rebuild comes after eps*n0/6 updates (rounded up, rounded down, or exceeded).
q = int(6 / eps)
for wait in (lambda s: -(-s // q), lambda s: s // q, lambda s: s // q + 1):
    size = 0
    while size < n:
        size += max(1, wait(size))
    assert size > n
print('Appendix B p. 16: no rebuild at size n')

# Exact dyadic factors, keeping enormous powers as integer exponents.
old, new = (mid, 1), (lo, mid)
old_width, new_width = old[1] - old[0], new[1] - new[0]
assert old_width == pow2(-1) and new_width == pow2(-2)
rank_exp = -d - 2
assert rank_exp == -n - 1
print('rank probability 2^(-n-1)')


# Final insertion: every pivot reachable from a sample is an old vertex of rank > mid.
def scans(size, rank):
    return (size - 1) * rank <= coef * max(1, (size - 1).bit_length())


scan = scans(n, new[0])
can_accept = old[0] < new[1]
assert not scan and samples > 0 and not can_accept
pivot_u = None if not (scan or can_accept) else 'assigned'
assert pivot_u is None
print('Algorithm 3 lines 18-20: sample size', samples, 'line 21:', can_accept, 'lines 24-25: singleton')

# Clique symmetry: every closed neighborhood is the full vertex set.
assert d + 1 == n
pairs = n * d // 2
ref = pairs - n * (n - 1) // 2
light = d <= F(n, 3)
heavy = d >= beta * n
poor = d <= alpha * d and not light
bad = light or heavy or (d <= 3 * alpha * beta * d and not light)
good_count = 0 if bad else n
lost = (d if bad else 0) >= beta * (0 if bad else d)
bad_cluster = poor or good_count < gamma * n
assert not (bad or lost or bad_cluster)
A = pairs if bad or lost or bad_cluster else ref
A_size = 1 if bad or lost or bad_cluster else good_count
assert A == ref == 0 and A_size > 1 and pivot_u is None
print('Definitions 2.3-2.5: good vertices', good_count, 'lost:', lost)
# Even putting all old nodes together cuts every edge incident to u.
cut = pairs - d * (d - 1) // 2
assert 0 < cut == d <= pairs and rank_exp < 0
assert 4 * (1 + 50 * eps) * A == 4 * (1 + 1000 * eps) * ref == 0 < cut
print('Section 3.4: u outside all B_v, A cluster size', A_size, 'ref and A cost', A)
print('expected cost >= (n-1) * 2^(-n-1) > 0')

# Repair: a graph that is not a disjoint union of cliques has an induced path a-b-c;
# all 5 partitions of {a, b, c} (labels below) violate at least one of its pairs.
edge = {(0, 1): True, (1, 2): True, (0, 2): False}
for lab in ((0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 1, 1), (0, 1, 2)):
    assert sum((lab[i] == lab[j]) != e for (i, j), e in edge.items()) >= 1
assert F(pairs) * eps / n**2 < eps  # exceptional event of probability eps/n^2
print('repair: every clustering costs >= 1; factor 5 * 4 =', 5 * 4)
print('OK')
