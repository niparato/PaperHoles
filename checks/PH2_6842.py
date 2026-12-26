from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import isqrt, perm

print('Lemma 16 (p. 18), Definition 17 and Theorem 18 (p. 19); Theorem 11')
pairs = [(F(1, 3), F(1, 5)), (F(1, 9), F(1, 11))]
half = F(1, len(pairs))
first_tail = F(1, 2**(3+4))
tail_bound = first_tail / (1-half)
minimum = F(1, 16)
assert minimum <= min(map(sum, pairs)) <= max(map(sum, pairs)) + tail_bound <= 1
print(pairs, 'OPT minimum required', minimum, 'tail bound', tail_bound)
for n in range(2, 65):
    tail = tuple(F(1, 2**(j+4)) for j in range(3, n+1))
    outcomes = [pair + tail for pair in pairs]
    m = len(set().union(*outcomes))
    M = 2**(n+2)
    assert m == n+2 <= n*n and M >= n
    assert sum(tail) < tail_bound
    for w in outcomes:
        assert len(set(w)) == n and 0 < min(w) <= max(w) <= 1
        assert minimum <= sum(w) <= 1
    assert minimum <= sum(map(sum, outcomes))*half <= 1
    if n in (2, 32, 64):
        print(n, m, M, 'm^3/M', F(m**3, M))

# Enumerate the two-element instance. A fixed host permutation just
# relabels the uniform injections, so averaging over it changes nothing.
M = 2**(2+2)
host = range(M)
for order in permutations(range(2)):
    law = Counter()
    for path in permutations(host, 2):
        image = dict(zip(order, path))
        prob = F(1)
        for k in range(2):
            assert len(set(path[:k+1])) == k+1  # free rank
            prob /= M-k
        law[image[0], image[1]] += prob
    assert len(law) == perm(M, 2) and set(law.values()) == {F(1, perm(M, 2))}
    # Every ordered pair extends to a permutation, preserving free ranks.
    for pair in law:
        extension = pair + tuple(u for u in host if u not in pair)
        assert set(extension) == set(host) and len(extension) == M

for N in (1, 2, 5):
    counts = Counter()
    local = Counter()
    for image, prob in law.items():
        for weights, labels in product(pairs, product(range(N), repeat=2)):
            # Sparse vector on (host, weight class, label); other entries zero.
            v = {(u, w, l): w for u, w, l in zip(image, weights, labels)}
            mass = prob * half / N**2
            counts[tuple(sum(c == a == w for (_, c, _), a in v.items())
                         for w in pairs[0])] += mass
            local[tuple(v.get((u, w, 0), 0) == w for u, w in enumerate(pairs[0]))] += mass
    assert counts == {(1, 1): half, (0, 0): half}
    joint = local[True, True]
    marginals = [sum(p for event, p in local.items() if event[i]) for i in range(2)]
    independent = marginals[0]*marginals[1]
    assert joint == F(1, 2*M*(M-1)*N**2)
    assert independent == F(1, 4*M**2*N**2)
    print('N', N, counts, 'joint vs product', joint, independent)

# For arbitrary pairwise-independent indicators, cross terms factor;
# each diagonal variance a(1-a) is at most a. Apply the covariance bound.
delta = F(1, 64)
one = sum(q for (x, y), q in counts.items() if x == 1) + delta
p = sum(q for (x, y), q in counts.items() if x >= 2) + delta
root = F(isqrt(p.numerator), isqrt(p.denominator))
assert root**2 == p
# sqrt(mu) <= (1+mu)/2 gives mu <= intercept + slope*mu.
intercept, slope = one + root/2, p + root/2
assert slope < 1
upper = intercept/(1-slope)
lower = counts[1, 1] - delta
gap = lower - upper**2
print('TV, one, tail, sqrt(tail)', delta, one, p, root)
print('mean bound', upper, 'joint lower bound', lower, 'gap', gap)
assert gap > 0
print('OK')
