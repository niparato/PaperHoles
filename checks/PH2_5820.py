from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import prod, isqrt

getcontext().prec = 50


def dec(q):
    return D(q.numerator) / q.denominator


print('Theorem 5.1 p. 6; A.1 p. 17; raw-sum formula p. 18; (8)-(10), (11); Theorem 5.2')
eps = Q(1, 10**8)
d = (Q(1,10), Q(3,5), Q(1,5), Q(1,10))
f = (Q(1,10), Q(3,10), Q(1,2), Q(1,10))
ga = (Q(1,10), Q(63,80), Q(1,80), Q(1,10))
gb = (Q(1,10), Q(4,5)-eps, eps, Q(1,10))
F = ((f, f), (ga, gb))
weights = (Q(1,2), Q(1,2))
pseudo = (d, d)
t, lam, B = Q(1,5), 1, 32
n, power, delta = 1, 24, Q(1,4)
m = 2**power - n
N = n + m
assert 0 < delta < 1 and n > 0 and m > 0 and lam > 0 and 0 < t < 1
assert sum(weights) == 1 and min(weights) > 0
print('n, m, delta, lambda, t:', n, f'2^{power}-1', delta, lam, t)
print('epsilon = 10^-8; B =', B)
for p in (d, f, ga, gb):
    print(*(str(x) for x in p))
    assert len(p) == 4 and sum(p) == 1 and min(p) >= eps > 0
    assert max(y/x for y,x in zip(d,p)) <= 1/eps  # KL gradient, infinity norm
print('gb second component:', gb[1]+eps, '-', eps)
assert -dec(eps).ln() + lam < B  # KL plus one hinge on the restricted simplex
pairs = list(combinations(range(1, len(d)-1), 2))
assert pairs == [(1,2)] and d[1]-d[2] == Q(2,5) > t
K, P = {}, {}
for h, outputs in enumerate(F):
    for x, p in enumerate(outputs):
        y = pseudo[x]
        assert y == d
        P[h,x] = sum((max(0, p[k]-p[j]) for pair in pairs
                      for j,k in permutations(pair) if y[j]-y[k] > t), Q(0))
        assert P[h,x] == (t if h == 0 else 0)
        # exp(10 KL) is rational, so compare KL values exactly.
        assert all((10*a).denominator == 1 for a in d)
        K[h,x] = prod((a/b)**int(10*a) for a,b in zip(d,p))
        assert K[h,x] >= 1
        kl = dec(K[h,x]).ln()/10
        assert 0 <= kl + lam*dec(P[h,x]) <= B
        print(h, x, 'KL, PRR:', f'{kl:.6f}', P[h,x])
assert all(K[0,x] < K[1,x] for x in range(2))
# Each PRR is constant across inputs, so no unlabeled draw changes the result.
gaps = [dec(K[1,x]/K[0,x]).ln()/10 + lam*dec(P[1,x]-P[0,x]) for x in range(2)]
pop = sum(dec(w)*gap for w,gap in zip(weights,gaps))
assert gaps[0] < 0 < gaps[1] and pop > 0
assert K[0,0] == K[0,1]
proof_gap = dec(K[1,1]/K[1,0]).ln()/20
assert abs(proof_gap - (pop-gaps[0])) < D('1e-45')
# Raw sum without the factor 1/N: for the class {f, g}, twice the complexity is E|sum of sign*gap|,
# which is at least E|gap| (Jensen), hence at least the population difference.
mean_abs = sum(dec(w)*abs(gap) for w,gap in zip(weights,gaps))
assert weights == (Q(1,2), Q(1,2)) and mean_abs >= pop
for size in range(1, 7):
    total = sum(abs(sum(s*gaps[x] for s,x in zip(signs, xs)))
                for signs in product((1, -1), repeat=size) for xs in product(range(2), repeat=size))
    twice_raw = total / 4**size
    assert twice_raw > mean_abs - D('1e-40')
    print('draws:', size, ' twice the raw sum:', f'{twice_raw:.6f}', '>= mean |loss difference|:', f'{mean_abs:.6f}')
root = isqrt(N)
assert root**2 == N
coeff = 2*len(F)*B  # 2/N normalization, sum of absolute sign sums
upper = D(2*coeff)/root + B*((1/dec(delta)).ln()/(2*N)).sqrt()
print('complexity coefficient, sqrt N:', coeff, root)
for name, value in [('empirical A', gaps[0]), ('population', pop), ('Step 1 gap', proof_gap), ('allowance upper bound', upper)]:
    print(name, f'{value:.6f}')
margin = D('1.28')
assert pop-upper > margin and proof_gap > upper
failure = sum(w for w,gap in zip(weights,gaps) if gap < 0 and pop > upper)
assert failure > delta
print('excess >', margin, 'failure probability', failure)
print('OK')
