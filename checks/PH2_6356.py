from fractions import Fraction as F
from math import exp, sqrt, fsum, isclose
from itertools import product

# Equation (18), Lemma 9 and (40), p. 17
print('Product (18); mesh (40), p. 17')
d = K = L = beta = 1
h = F(1, 64)
alpha, gamma = 64, 192
eps = F(1, 256)
A, delta = F(1, 32), F(1, 4096)
sigma = A * eps**2 / 16
print('h alpha gamma epsilon A delta sigma', h, alpha, gamma, eps, A, delta, sigma)
assert gamma >= 3*alpha and alpha >= beta > 0 and h > 0 and K > 0
assert sigma > 0 and 8*sigma/A < eps**2
assert 0 < delta < 1 and 2*A < 1
T = alpha*h
kappa = h**2
assert T == 1 and kappa*h/h**3 == 1
print('query factors', K, alpha*d*h*K*L, 'kappa', kappa)

# Integrate in local coordinates (rescale the narrow bump before quadrature).
def bump(x):
    return exp(-1/(x*(1-x))) if 0 < x < 1 else 0


def mean(fun, m=4096):
    return fsum(fun((i+0.5)/m) for i in range(m))/m


area = mean(bump)
b = lambda x: bump(x)/area
odd = lambda x: (2*x-1)*b(x)
norm = sqrt(mean(lambda x: odd(x)**2))
g = lambda x: odd(x)/norm
hidden = lambda x, z: (1+z*g(x)/sqrt(1+g(x)**2))/2
prep = lambda x: 0.5/(1+b(x)/float(delta))  # x spans the final delta
assert area > 0 and norm > 0 and b(0) == b(1) == 0
assert isclose(mean(b), 1) and isclose(mean(lambda x: g(x)**2), 1)
for i in range(1025):
    x = i/1024
    assert g(x) == -g(1-x) and 0 < prep(x) <= L
    for bit in (0, 1):
        assert 0 < hidden(x, bit) <= L
        assert isclose(hidden(x, bit)+hidden(1-x, bit), 1)
# Exact integrals from normalization: int u = int b, int g^2 = 1.
# Pairing r,1-r gives mean reciprocal 2(1+z*g^2).
prep_time = 2*(1-delta)+2*(delta+1)
assert isclose(2*(1-delta)+delta*mean(lambda x: 1/prep(x)), prep_time)
times = [2*(1+bit) for bit in (0, 1)]
for bit in (0, 1):
    assert isclose(mean(lambda x: hidden(x, bit)), 0.5)
    assert isclose(mean(lambda x: 1/hidden(x, bit)), times[bit])
print('times in P units', prep_time, times)
# S ranges from 0 to 1; v is supported in [-2,3].
fmax = (3-(-2))*L
phase = h**4*(alpha**2+beta)*L**2/2 + fmax*(h**4+gamma*h**3)
assert phase < eps
print('f bound', fmax, 'phase', phase)

speed = F(1, 2)
ratio = 8
period = speed*prep_time  # in P units
shift = speed*(times[1]-times[0])
assert period == 2*shift == 2 and 1-delta < shift
assert -1 < -A and 1+speed*T < 2
assert speed*T - period*A - A/ratio > A/ratio  # all left cells exit
assert speed*T + F(1, 2) <= 1  # phase coefficient on cross term
assert period*A + A/ratio < 1
je = 1-shift/(period*ratio)
root = F(1, 64)
assert root**2 == delta
jo = 2*root
assert je == F(15, 16) and jo == F(1, 32)
err = kappa + 2*3*eps
even, odd_bound = je/2-err, jo/2+err
lo, hi = F('0.44'), F('0.08')
assert even > lo > hi > odd_bound
print('overlap', je, jo, 'moment', even, odd_bound)
print(f'thresholds {float(lo):.2f} {float(hi):.2f} gap {float(lo-hi):.2f}')

# A mesh missing a bit, even when concentrated in the hidden region.
M = 8
n = M+1
N = ratio*n
P = A/N
mesh = [n*P*i/(M-1) for i in range(M)]
miss = next(j for j in range(n) if not any(j*P < x < (j+1)*P for x in mesh))
def samples(z):
    return [hidden(float(x/P-miss), z) for x in mesh]

assert samples(0) == samples(1) and even-odd_bound > lo-hi
print('mesh', M, 'bits', n, 'unchanged samples', samples(1), 'moment gap >=', even-odd_bound)
for B in range(n+1):
    crossing = P*((n-B)*times[0]+B*times[1])
    ends = [n*P+speed*(T-crossing-i*P*prep_time) for i in range(N+1)]
    assert ends[-1] > n*P and ends[0] == F(1, 2)-B*P
    assert ends[-1] == ends[0]-2*A
    assert all(x-y == 2*P for x,y in zip(ends, ends[1:]))
    if B%2 == 0:
        assert F(N-B//2, N) >= je
    else:
        assert (B*P) % (2*P) == P

# Boolean monomials are indexed by subsets. Check parity orthogonality
# and its conflict with the separation at the largest excluded budget.
Q = (n-1)//4
strings = list(product((0, 1), repeat=n))
signs = [(-1)**sum(z) for z in strings]
for mask in range(1 << n):
    if mask.bit_count() <= 4*Q:
        assert sum(s for i,s in enumerate(signs) if i & mask == mask) == 0
assert sum(even if s == 1 else -odd_bound for s in signs) > 0
print('excluded Q', Q, 'degree', 4*Q, '<', n)
print('OK')
