from fractions import Fraction as F
from math import exp, log, sqrt, isclose

lo, hi = F(1), F(4, 3)
rho = F(1, 2)
mid = (lo + hi) / 2
assert 0 < lo < mid < hi

# Product of normalized uniform measures on the L intervals.
density = 1 / (hi - lo)
assert density * (hi - lo) == 1


def cdf(x):
    return density * (min(hi, max(lo, x)) - lo)


# Each gap is affine in length: check its initial value and slope.
def positive(gap):
    assert gap(3) > 0 and gap(4) - gap(3) >= 0


assert 0 < rho <= 1
positive(lambda n: n * rho - 1)
positive(lambda n: hi + (n - 1) * lo - n * rho * hi)
for x in (F(1, 2), mid):
    positive(lambda n: (n - 1) * lo - (n * rho - 1) * x)

print('Theorem 1 (p. 4), (5), (7), (8); Appendix A.1 (p. 14)')
for L in (3, 4):
    assert F(1, L) < rho <= 1
    # Check the two score conventions with the last row as query.
    rows = [(log(u), 1) for u in (lo, mid, hi, lo)[:L]]
    for scale in (1, sqrt(len(rows[0]))):
        q = (scale * rows[-1][1], 0)
        for key in rows:
            score = sum(a * b for a, b in zip(key, q)) / scale
            assert isclose(exp(score), exp(key[0]))

    others_min = (L - 1) * lo
    largest = hi / (hi + others_min)
    threshold = 1 / (L * rho)
    assert largest == F(4, 3 * L + 1) < threshold == F(2, L)
    # The support bound holds for each coordinate, hence also jointly.
    marginal = int(largest <= threshold)
    joint = int(all(largest <= threshold for _ in range(L)))
    sparse = 1 - joint
    assert sparse == 1 - marginal**L == 0
    upper_min = L * lo * threshold
    assert upper_min == 2
    print(f'L={L}, rho={rho}, max={largest}, threshold={threshold}, (19): {sparse} >= {1-marginal**L}')
    for x in (F(1, 2), mid):
        assert 0 < x <= upper_min
        head = cdf(x)
        cutoff = (L * rho - 1) * x
        assert cutoff < others_min
        tail = F(1)  # the whole product support is in the tail event
        fixed = cdf(x)  # x <= S/(L*rho) everywhere
        product = head * tail
        bound = 1 - product**L
        assert marginal > fixed == product
        assert (1 - head) * (1 - tail) <= sparse < bound
        if x == mid:
            assert lo < x == F(7, 6) < hi and head == F(1, 2)
            assert bound == 1 - F(1, 2**L)
        else:
            assert head == 0 and bound - sparse == 1
        print(f'x={x}, head={head}, tail={tail}, (20): {marginal} > {product}, (8): {sparse} < {bound}')
print('OK')
