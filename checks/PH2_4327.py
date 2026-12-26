from fractions import Fraction as Q
from math import log, prod

print('Theorem 4.3; Assumptions 3.1, 3.2, 3.3; (13), (112), (138)-(139) p. 37, (141) p. 38, (147) p. 38; Lemma C.4 p. 25')
width, c0, decay = Q('1.01'), Q('0.1'), Q(3, 2)
step = width.denominator
print(f'd exponent step {step}, width exponent {float(width)}, c0 {float(c0)}')

# One bit of the Walsh inner product: equal bits give 2, unequal bits give 0.
bit = [[sum((-1)**(r*(a+b)) for r in range(2)) for b in range(2)] for a in range(2)]
assert bit == [[2, 0], [0, 2]]

# Conditional on a representative active index 0; all pairs are symmetric.
Cs = Q(1, 4)
outcomes = [(s, j, prob/2) for s in (-1, 1) for j, prob in [(0, 1-Cs), (1, Cs)]]
assert sum(w for s, j, w in outcomes) == 1
missing = sum(w for s, j, w in outcomes if j != 0)
matched = sum(w for s, j, w in outcomes if (s if j == 1 else 0) == s)
assert missing == matched == Cs and 0 < Cs < Q(1, 2)
print('missing, spurious:', missing, matched)

# Standard normal even moments by integration by parts.
def moment(k):
    return prod(range(1, k, 2))

v, fourth = moment(2), moment(4)
var = fourth - v**2
trace_cut, captured_cut = Q(1, 2), Q(1, 4)
cheb = var/(v-trace_cut)**2
markov = 1/captured_cut**2
floor = (trace_cut-captured_cut)/2
print('Chebyshev, Markov, loss coefficient:', cheb, markov, floor)

# The odd part of ReLU is t/2, so the odd part of G is V^T W x/2.
assert all(max(t, 0)-max(-t, 0) == t for t in (Q(-7, 3), Q(-1), Q(0), Q(2, 5), Q(9)))

previous = 0
for h in (1, 2, 3):
    k = step*h
    d = 2**k
    d1 = d**2
    m = 2**int(k*width)
    assert m**step == d**width.numerator
    bits = d1.bit_length()-1
    assert d <= d1 == 2**bits and d % 2 == 0
    entry = Q(1, 2**(bits//2))
    assert bit[0][0]**bits * entry**2 == 1 and bit[0][1]*2**(bits-1) == 0
    assert entry**2 == Q(1, d1)
    active = 2*Q(1, 2*d)
    assert active == Q(1, d) and active*(1-Cs)+active*Cs == active
    assert Cs*log(d) > 1
    sigma2 = Q(1, 2**int(k*decay))
    assert sigma2**decay.denominator == Q(1, d**3) and sigma2*d1 > 1
    assert 2 > decay > (1+c0)/2 and width < 2
    assert sigma2**2 * 2**int(k*(1+c0)) < 1 < log(d)
    total, high = d**2+d**3, Q(1, d+1)
    mean = total*high
    assert mean == d**2 and total-mean == d**3
    count_fail = mean*(1-high)/(mean/2)**2
    assert count_fail <= Q(4, d**2)
    p = d1-d
    # Both conditional failure bounds decrease with N.
    for N in (d**2//2, d**2, 3*d**2//2):
        assert d**3//2 <= total-N <= 2*d**3 and m < min(p, N)
        tr = p*N*v
        variance = p*N*var
        # Sum squared inner products of rows: diagonal and off-diagonal.
        tr2 = p*(N*fourth+N*(N-1)*v**2) + p*(p-1)*N*v**2
        assert tr2 == p*N*(p+N+1)
        small = variance/(tr-trace_cut*p*N)**2
        large = m*tr2/(captured_cut*p*N)**2
        assert small == cheb/(p*N) and large == markov*m*(p+N+1)/(p*N)
        success = 1-count_fail-small-large
        assert success > Q(1, 2)
        loss = sigma2*(trace_cut*p*N-captured_cut*p*N)/(2*N)
        assert loss == sigma2*p/8 and Q(p, d1) == 1-Q(1, d)
        assert loss >= 2**(k//2)/16
        expected = success*loss
        assert expected*d > 1 and N*expected > expected
        if N == d**2//2:
            ratio = expected*d
            assert ratio > previous
            previous = ratio
            print('h', h, 'failure <=', float(1-success), 'expected loss lower bound / (1/d):', float(ratio))

    # Fresh pair: the noise of y adds d1*sigma^2/2 = sqrt(d)/2 to the loss of every decoder.
    root = 2**(k//2)
    noise = d1*sigma2/2
    assert root**2 == d and noise == Q(root, 2)
    # Best linear map x -> c H M^T x: c(1/d+sigma^2) = 1/d makes the residual uncorrelated with x.
    c = 1/(1+d*sigma2)
    assert c*(Q(1, d)+sigma2) == Q(1, d)
    clean = ((1-c)**2 + c**2*d*sigma2)/2
    assert clean == d*sigma2/(2*(1+d*sigma2)) == Q(1, 2*(root+1)) and clean*d > root/4
    print('  noise term', float(noise), 'clean-text loss >=', float(clean), 'divided by 1/d:', float(clean*d))
    # Mean over coordinates for G = 0, also at the upper end sigma^2 = 1/d of Lemma C.4.
    for s2 in (sigma2, Q(1, d)):
        zero = (1+d1*s2)/(2*d1)
        assert s2/2 < zero <= Q(1, d)
print('OK')
