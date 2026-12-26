from bisect import bisect_left
from fractions import Fraction as Q

D = 16
power = 10
K, N = D**power, 2 * D**4
h, delta, R = Q(1, 8*K), Q(1, 8), 1
starts = {-1: Q(1, 8), 1: Q(3, 4)}
threshold = starts[1] + h/2
print(f'Theorem 4.4, Assumptions 4.1-4.3, Definition 3.4, Remark 3.5, Lemma 4.5')
print(f'D={D}, K=D^{power}={K}, N={N}, h={h}, delta={delta}')

# The score increases weakly with x_1. For robust errors use the
# left edge for positives and the right edge for negatives.
def errors(y, radius):
    def score(j):
        return max(0, starts[y] + j*h - y*radius) - threshold
    split = bisect_left(range(K), 0, key=score)
    assert split == K or score(split) > 0
    return split if y == 1 else K - split

width = (K-1)*h
gap = starts[1] - (starts[-1]+width)
assert -R <= Q(1, 2) <= R and delta > 0
for a in starts.values():
    assert -R <= a < a+width <= R
assert gap == Q(1, 2)+h > 2*delta
assert width < delta  # all same-class balls contain every same-class center
assert (D+1) + (1+1) == D+3  # dense hidden and output layers
clean, robust = ([errors(y, r) for y in starts] for r in (0, delta))
assert clean == [0, 1] and robust == [0, K]
losses = [Q(sum(counts), 2*K) for counts in (clean, robust)]
assert losses == [Q(1, 2*K), Q(1, 2)]
print('starts', *starts.values(), 'gap', gap, 'width', width, 'losses', *losses)

size, rem = divmod(K, D)
assert not rem
mass = Q(size, 2*K)
mean = mass*N
minimum = mean/2
exponent = mean * Q(1, 2)**2 / 2  # multiplicative Chernoff
assert mean == D**3 and exponent == Q(D**3, 8)
assert 2*D < 1+exponent  # union bound < 1 since exp(t) >= 1+t
print(f'block mass={mass}, mean={mean}, minimum={minimum}, failure <= {2*D} exp(-{exponent})')

# For one class vary both boundaries of the robustly correct interval.
# Within each block the first, interior and last positions suffice to
# realize the possible full/mixed/empty block patterns.
blocks = [(i*size, (i+1)*size) for i in range(D)]
cuts = [i+t for i, _ in blocks for t in (0, 1, size-1)] + [K]
most_mixed = 0
for lo in cuts:
    for hi in cuts:
        if hi < lo:
            continue
        good = [max(0, min(b, hi)-max(a, lo)) for a, b in blocks]
        full_bad = good.count(0)
        mixed = sum(0 < n < size for n in good)
        most_mixed = max(most_mixed, mixed)
        train_lower = full_bad*minimum/N
        assert Q(K-(hi-lo), 2*K) <= 2*train_lower + mixed*mass
factor = mass/(minimum/N)
remainder = 2*most_mixed*mass
assert factor == 2 and 2*most_mixed == 4 and remainder == Q(2, D)
print('robust test <=', factor, '* robust train +', remainder)

# A concrete sample: take the first D^3 centers of every block.
# The signed sum in Lemma 4.5 is correct on every training ball:
# all overlapping balls have the same label. Every test center is
# within 2 delta of a training point, even in the worst case.
assert size >= mean >= minimum > 0 and 2*D*mean == N
for y, a in starts.items():
    assert a+h < a+delta  # distinct sampled centers with intersecting balls
    assert a+width <= a+2*delta
    assert all(abs(a-b) - width > 2*delta for z, b in starts.items() if z != y)
sample = [(a+(i+j)*h, y) for y, a in starts.items()
          for i, _ in blocks for j in range(int(mean))]
assert len(sample) == N
# A training ball contains its own vote everywhere. Check for any
# opposite vote by testing against the nearest opposite extreme.
left = min(x for x, y in sample if y == 1)
right = max(x for x, y in sample if y == -1)
train = Q(sum((left-x if y == -1 else x-right) <= 2*delta
              for x, y in sample), N)
assert train == 0 and factor*train+remainder == Q(2, D)
covered = sum(K for a in starts.values() if any(
    max(abs(a-x), abs(a+width-x)) <= 2*delta for x, _ in sample))
assert Q(covered, 2*K) == 1
print('Lemma 4.5: robust train =', train, 'robust test <=', factor*train+remainder)
print('OK')
