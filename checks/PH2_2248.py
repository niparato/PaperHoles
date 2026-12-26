from fractions import Fraction as F
from math import comb, log

p, q = F(3, 4), F(1, 4)
a, b = F(3, 8), F(1, 2)
D, epsilon, alpha = 5, F(1, 4), F(1, 2)
assert 0 < q < p < 1 and 0 < epsilon < F(1, 2) and 0 < alpha < 1
power = 4
assert power + 1 <= D
print('Theorem 7 p. 10; Theorem 23 p. 38; Lemma 42 (279) p. 66; (284) p. 67')

# Each two-step history is an oriented edge, once per exploration scheme.
for k in range(5, 12):
    edges = [{0, i} for i in range(1, k + 1)]
    degrees = [sum(v in e for e in edges) for v in range(k + 1)]
    assert min(degrees) == 1 and max(degrees) == k
    histories = [e for e in edges for root in e]
    boundary = [sum(len(e & pair) == 1 for e in edges) for pair in histories]
    lhs = F(sum(boundary), len(histories))
    rhs = 2 * F(sum(degrees), len(degrees))
    assert min(boundary) == max(boundary) == k - 1
    assert lhs > rhs == F(4*k, k+1)
    counts = [sum(v in pair for pair in histories) for v in range(k+1)]
    assert counts[0] == len(histories) and all(c*k == len(histories) for c in counts[1:])
    assert sum(d*c for d, c in zip(degrees, counts)) > rhs * len(histories)
    assert lhs <= 2 * max(degrees)
    print('k, mean boundary, claimed bound:', k, lhs, rhs)

risk = []
for x, r in enumerate((q, p)):
    errors = {abs(a + b*(y-q) - x): prob for y, prob in enumerate((1-r, r))}
    assert errors == {F(1,4): F(3,4), F(3,4): F(1,4)}
    risk.append(sum(err**2 * prob for err, prob in errors.items()))
prior = F(1, 2)  # limiting fraction of leaves
var = prior*(1-prior)
assert risk[0] == risk[1] == F(3,16) < var
assert risk[0]/var == F(3,4)
print('limiting MSE, variance, ratio:', risk[0], var, risk[0]/var)


def add_binomial(moments, count, prob, shift):
    # Add Bin(count, prob) - shift. Falling factorial moments of Bin
    # give ordinary moments via the binomial finite-difference formula.
    out = []
    for d in range(len(moments)):
        values = [sum(comb(d,j)*moments[j]*(i-shift)**(d-j)
                      for j in range(d+1)) for i in range(d+1)]
        total = 0
        for i in range(d+1):
            total += comb(count,i)*prob**i*values[0]
            values = [v-u for u,v in zip(values, values[1:])]
        out.append(total)
    return out


def finite(n):
    k = n//2
    scale = (p-q)*k
    assert 1 <= k and k+1 <= n and F(k,k+1) < 1 <= n**(F(1,2)-epsilon)
    assert D <= log(n)**alpha
    pi = F(k+1,n)
    variance = pi*(1-pi)

    def weights(m):  # m planted edges among the n-2 summands of U
        assert 0 <= m <= n-2
        raw = add_binomial([1]+[0]*(2*power), m, p, 0)
        raw = add_binomial(raw, n-2-m, q, (n-2)*q)
        assert raw[1] == (p-q)*m
        return raw[power]/scale**power, raw[2*power]/scale**(2*power)

    w0, v0 = weights(0)
    _, v1 = weights(1)
    noise = q*(1-q)
    assert noise == p*(1-p)
    mse = 0
    # Anchor outside or a leaf. Noncenter anchor edges are independent
    # of all weights and have zero mean after subtracting q.
    for x, count in enumerate((n-k-1, k)):
        w, v = weights(k-x)
        shift = x*(p-q)
        other = (k-x)*v1 + (n-2-k+x)*v0
        conditional = ((a-x)**2 + 2*(a-x)*b*w*shift
                       + b**2*(v*(noise+shift**2) + noise*other))
        mse += F(count,n)*conditional

    # Anchor is the center. Two distinct leaf weights share one edge.
    joint = 0
    for y, prob in enumerate((1-q, q)):
        moment = add_binomial([1]+[0]*power, n-3, q, (n-2)*q-y)[power]
        joint += prob*(moment/scale**power)**2
    center = ((a-1)**2 + 2*(a-1)*b*scale*w0
              + b**2*((n-1)*noise*v0 + (p-q)**2*(k*v0+k*(k-1)*joint)))
    mse += center/n
    assert 0 < mse < variance and center < 1
    print('n, finite MSE/variance:', n, float(mse/variance))


for size in (10**12, 10**12+1):
    finite(size)
print('OK')
