from fractions import Fraction as Q
from itertools import product
from math import comb, e, exp, floor, isclose, log2, prod

print('Theorem 3.7 (p. 5), Eq. (10); Lemma D.7 pp. 23-24, Eq. (39) p. 25; Examples 1.1, 3.1')
d, shift, p, a = 6, 3, Q(1, 5), 2048
R, delta = 2, Q(1, 4)
assert 0 < delta < 1 and 0 < p < 1
assert shift - 1 == 2 and (shift + 1)**2 + d - 1 <= 5**2
for y, z in product(range(2), repeat=2):
    for laplace in (0, 1):  # endpoints for the affine mixture
        assert 0 <= Q(a*y*z + laplace, a+1) <= 1 and 0 <= y*z <= 1
assert len({y*1 for y in range(2)}) == 2

scale = 16
height = Q(1, scale)
assert scale > 4  # support radius below half a cell
# t=1/(1-s)>=1: gradient <= (8/16) t^2 exp(1-t), maximal bound at t=2.
grad = height * 2 * scale**0.5 * 4 / e
assert isclose(grad, 2/e) and grad < 1
# On the central cube of side 1/8 use exp(-x) >= 1-x.
s_max = scale*d*Q(1, 16)**2
integral_lower = Q(1, 8)**d * height * (1-s_max/(1-s_max))
assert 0 < integral_lower <= height <= Q(1, 4)
print('s factor', scale, 'height', height, 'gradient <= 2/e', grad, 'integral >=', integral_lower)
slopes = (p/(1-p), -1)
probs = (1-p, p)
assert sum(w*c for w, c in zip(probs, slopes)) == 0 and sum(probs) == 1
for c in slopes:
    assert abs(c)*grad <= 1 and 0 < 1+c*height <= R
assert (max(slopes)-min(slopes))*height <= shift-1

# Use the weaker m <= 1/4 to bound the factors of F'.
lo, hi = p*(1-Q(1, 4)), p
for q in (lo, hi):
    cov = sum(w*(y-q)**2 for y, w in enumerate((1-q, q)))
    assert cov**2 == q**2*(1-q)**2
slope = 2*lo*(1-hi)*(1-2*hi)
assert slope > Q(1, 8)
loss = p/8
# Squaring E[XY] - E[X]E[Y] gives these orders and coefficients.
terms = [(2, 1), (4, 1), (3, -2)]
change = sum(k*abs(c) for k, c in terms)*sum(w*abs(c) for w, c in zip(probs, slopes))
gap = (a*loss-change)/(a+1)
assert gap > Q(1, 50)
print('q range', lo, hi, 'derivative >=', slope, 'tag loss/m >=', loss)
print(f'({a}m/{loss.denominator}-{change.numerator}m/{change.denominator})/{a+1} = {gap}m > m/50')
# Union bounds on collisions and overlaps, in units of 1/n.
print('bias and variance constants', sum(comb(k, 2)*abs(c) for k,c in terms),
      sum(k*abs(c) for k,c in terms)**2)

# Concrete sample, including a boundary point. Check Eq. (4) against
# the centered linear Y feature form of the same statistic.
y = [0, 1, 0, 1, 0]
n = len(y)
u = [(Q(i,n),)*d for i in range(n)]
M = 1
while M**d < 2*n:
    M += 1
occupied = {tuple(floor(M*t) for t in v) for v in u}
empty = set(product(range(M), repeat=d)) - occupied
assert len(empty) >= Q(M**d,2) and Q(len(empty),M**(d+1)) >= Q(1,2*M)

def bump(v, j):
    s = scale*sum((M*t-h-Q(1,2))**2 for t,h in zip(v,j))
    return 0 if s >= 1 else height*exp(-s/(1-s))/M

weights = [1+slopes[z]*sum(bump(v,j) for j in empty) for v,z in zip(u,y)]
assert weights == [1]*n
x = [(v[0]+shift*z, *v[1:]) for v,z in zip(u,y)]
assert [int(v[0]>=shift) for v in x] == y
idx = range(n)
K = [[(a*y[i]*y[j]+prod(exp(-abs(t-h)) for t,h in zip(x[i],x[j])))/(a+1)
      for j in idx] for i in idx]
H = [[weights[i]*(int(i==j)-weights[j]/n) for j in idx] for i in idx]
trace = sum(K[i][j]*H[j][k]*y[k]*y[l]*H[l][i] for i,j,k,l in product(idx,repeat=4))/n**2
avg = Q(sum(y),n)
unit = sum(K[i][j]*(y[i]-avg)*(y[j]-avg) for i,j in product(idx,repeat=2))/n**2
assert isclose(trace,unit) and unit > 0
print('Eq. (4)', trace, unit)

# Compare log2 covering numbers with the interval bound (M1=5,M2=1).
for M in (16, 32, 64):
    separation = height/M
    r = separation/4
    assert 0 < 2*r < separation and r < min(R,2*5)
    lower = M**d
    upper = 8*5/r * log2(4*R/r)
    assert lower > upper
    print('M', M, 'r=1/(64M)', r, 'log2 packing', lower, 'interval upper', upper)
# M <= 2(2n)^(1/d); the gap dominates both sampling noise and
# all three terms after using sqrt(a+b) <= sqrt(a)+sqrt(b).
exponent = Q(1,d)
assert integral_lower*gap > 0 and exponent < min(Q(1,2), Q(2,3)/2, Q(1,3))
print('lower rate exponent', exponent, 'delta', delta)
# Corrected rate: log covering number r^(-k) log(1/r) in dimension k, r = n^(-1/(k+2)).
rates = {k: Q(1, k+2) for k in (1, d)}
assert all(1-k*x == 2*x for k, x in rates.items())  # r^(-k)/n = r^2
assert (2*rates[1], rates[1]) == (Q(2, 3), Q(1, 3))  # dimension 1 is Eq. (10)
assert exponent > rates[d]  # the example respects the corrected rate
print('corrected exponents', *(f'd={k}: {2*x}, {x};' for k, x in rates.items()))
print('OK')
