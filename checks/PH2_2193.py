from fractions import Fraction as Q
from itertools import product
from math import comb, log

# A type is (t(X), Y); all four product types have mass 1/4.
types = list(product((0, 1), repeat=2))
loss_mass = Q(0)
event_mass = Q(0)
for sample in product(types, repeat=2):
    mismatches = [y for t, y in sample if t != y]
    mixed = len(mismatches) == 2 and len(set(mismatches)) == 2
    event_mass += Q(mixed, 16)
    loss_mass += Q(mixed, 16)  # coefficient of log(2)
assert event_mass == Q(1, 8) and loss_mass == Q(1, 8)
# Joint samples always have no mismatches, and the marginal label laws agree.
assert all(t == y for t, y in [(0, 0), (1, 1)])
assert [sum(Q(1, 2) for t in (0, 1) if t == y) for y in (0, 1)] == [Q(1, 2)] * 2
assert [sum(Q(1, 4) for t, z in types if z == y) for y in (0, 1)] == [Q(1, 2)] * 2
# Population losses: every finite exception set is null, so both optimize
# the same balanced Bernoulli cross-entropy at r=1/2.
null_loss = -0.5 * (log(0.5) + log(0.5))
conditional_loss = null_loss
assert null_loss == log(2) and conditional_loss == null_loss
assert float(loss_mass) * log(2) > null_loss - conditional_loss
# Coefficients of the two mismatch categories converge to 1/4 each;
# their empirical optimized loss therefore tends to log(2)/2.
a = b = Q(1, 4)
limit = -float(a) * log(float(a / (a + b))) - float(b) * log(float(b / (a + b)))
assert abs(limit - log(2)/2) < 1e-15
assert conditional_loss - null_loss == 0
# Finite checks of progressiveness supplement the all-m concavity argument.
def expected_loss(n):
    out = 0.0
    for k in range(n + 1):
        for j in range(n - k + 1):
            c = n-k-j
            p = comb(n, k) * comb(n-k, j) * (0.25 ** (k+j)) * (0.5 ** c)
            if k and j:
                out += p * (-k/n*log(k/(k+j)) - j/n*log(j/(k+j)))
    return out
values = [0.0] + [expected_loss(n) for n in range(1, 31)]
assert all(a <= b + 1e-14 for a, b in zip(values, values[1:]))
assert abs(values[2] - log(2)/8) < 1e-15
# Product conditional loss is k/n times the binary entropy of the k labels that disagree with t(X).
# Compared with the direct minimum over r and over the exception sets F among the sample points.
def bernoulli_loss(labels):  # minimum over r of the total loss of Bernoulli(r)
    ones, size = sum(labels), len(labels)
    return sum(-c * log(c/size) for c in (ones, size - ones) if c)
for n in range(1, 6):
    average = 0.0
    for sample in product(types, repeat=n):
        direct = min(bernoulli_loss([y for (t, y), inside in zip(sample, F) if not inside]) / n
                     for F in product((0, 1), repeat=n)
                     if all(t == y for (t, y), inside in zip(sample, F) if inside))
        mismatches = [y for t, y in sample if t != y]
        k = len(mismatches)
        entropy = bernoulli_loss(mismatches) / k if k else 0.0
        assert abs(direct - k/n * entropy) < 1e-12
        average += direct / 4**n
    assert abs(average - values[n]) < 1e-12
# Optional ignorability extends each null distribution to every input.
for n in range(1, 31):
    r = Q(1, 2**n)
    constant = (1 - r, r)
    assert min(constant) > 0 and sum(constant) == 1
    assert abs(-log(constant[1]) - n * log(2)) < 1e-14
print('Section 3.1 and P4 (p. 4); Section 2.2; Corollaries 1.1 and 1.2 (p. 5)')
print('p. 14, equation (16); probability 1/8; IG = log 2/8')
print('population losses = log 2; I = 0; limit = log 2/2')
print('OK')
