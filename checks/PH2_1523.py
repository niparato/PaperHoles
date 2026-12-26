from fractions import Fraction as Q
from itertools import combinations
from math import comb, log

# The block loss bounds, including predictions outside the block, are piecewise
# linear in (t,a). Check every vertex of their common subdivision.
def block_check(u):
    for q in (Q(1, 2) - u, Q(1, 2) + u):
        # t >= 0, t <= 1, a >= 0, a <= 2t, a <= 2(1-t), t=q
        lines = [(1, 0, 0), (1, 0, 1), (0, 1, 0),
                 (-2, 1, 0), (2, 1, 2), (1, 0, q)]
        for (a1,b1,c1),(a2,b2,c2) in combinations(lines, 2):
            det = a1*b2-a2*b1
            if not det:
                continue
            t = Q(c1*b2-c2*b1, det)
            a = Q(a1*c2-a2*c1, det)
            if not (0 <= t <= 1 and 0 <= a <= min(2*t, 2*(1-t))):
                continue
            p, pj = t-a/2, 1-t-a/2
            own = max(q*pj, (1-q)*p)
            half_error = (q*(1-p)+(1-q)*(1-pj))/2
            e = abs(t-q)
            assert own >= Q(1,4)-u*u+(Q(1,2)-u)*e-a/2
            assert half_error >= Q(1,4)-u*u-u*e+a/4
            assert (own+2*half_error)/3 >= Q(1,4)-u*u+e/8

for k in (3, 10, 100):
    B = comb(k, 2)
    eps = Q(1, 2**(6*k))
    u, L = 256*eps, 1/eps**3
    m = Q(B, 64)/u**2
    N = 2**k-1-k-B
    assert u <= Q(1,24) and u*u <= eps/4 and L.denominator == 1
    assert m/(B*L) <= eps/4
    assert 1-4*m*u*u/B == Q(15,16)
    assert 1-(Q(15,16))**2 < Q(1,4) # TV < 1/2, testing error > 1/4
    lower = Q(1,4)-u*u+u/32-m/(B*L)
    assert lower > Q(1,4)+2*eps
    assert m == Q(k*(k-1), 2**23)/eps**2
    assert N == sum(comb(k,j) for j in range(3,k+1))
    # log(N/delta) <= 7k log 2; 2^-5k <= 2^-15.
    upper_coefficient = 7*log(2)/2**(5*k) + 1+6*log(2)
    assert upper_coefficient < 5.2
    block_check(u)
    print('k =', k, 'N =', N, 'epsilon =', eps, 'u =', u)
    print('B/(64u^2) =', m, 'gap/epsilon =', (lower-Q(1,4)-2*eps)/eps)
    print('upper coefficient =', upper_coefficient)

# On three labels, uniform truth and an arbitrary prediction p give at least
# (2 p_max + p_middle)/3 plus the probability of predicting outside.
# The minimum is 1/3. For two labels p=q gives q(1-q) <= 1/4.
assert Q(1,3) > Q(1,4)
assert Q(1,2)*(1-Q(1,2)) == Q(1,4)
blocks = list(combinations(range(1,4),2))
labels = [min(b) for b in blocks]
assert [labels.count(i) for i in (1,2,3)] == [2,1,0]
conditioned = [labels[i] for i,b in enumerate(blocks) if set(b)=={1,2}]
in_j = [y for y in labels if y in (1,2)]
assert conditioned == [1] and in_j.count(1)==2 and in_j.count(2)==1
print('Step 2: 1 versus 2/3, 1/3')
print('Constants: 256 64 23 12 10 5.2')
print('OK')
