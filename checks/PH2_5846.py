from fractions import Fraction as F
from math import log, log1p, exp, expm1, sqrt, pi

print('Theorem 5.9; Sections 4.2, B.4.1 p. 29; 5.1-5.6, 5.7, 5.8; (18)-(21)')


def integral(x, moment=0):
    return sum(F(c, i)*x**i for i, c in enumerate((6, -16, 10), 2+moment))


mass = integral(1)
neighbor = integral(1, 1)
absolute = 2*integral(F(3, 5))-mass
assert (mass, neighbor, absolute) == (F(1, 6), 0, F(253, 750))
print('integrals', mass, neighbor, absolute)
knot = F(1, 10)
scale = 1/(mass-knot)
assert scale == 15


def link(z):
    return z+scale*max(0, z-knot)**2


# Two indices exceed the knot: end nodes with m = 2, interior nodes with m = 4.
# The second ReLU is the line through link(z)-z at these two points.
high, inner = mass, 2*mass/3
weight = (link(high)-high-link(inner)+inner)/(high-inner)
bias = (link(inner)-inner)/weight-inner
print('link', scale, 'knot', knot, 'indices above it', inner, high, 'next index', mass/3)
print('second ReLU: bias', bias, 'output weight', weight)
assert (weight, bias) == (F(7, 6), F(-23, 210))
p = F(1, 2)
for r in range(1, 13):
    m = 2**r
    p += m*F(1, 2*r*(r+1)*m)
    assert p + F(1, 2*(r+1)) == 1
    # An end node has one incident interval, an interior node (m > 2) has two.
    for sides in ((1,) if m == 2 else (1, 2)):
        # Each incident interval has the same two hat integrals.
        z = sides*mass/(m-1)
        own = sides*(mass-neighbor)/(m-1)
        assert own == z and sides*absolute/(m-1) <= 1
        assert z in (inner, high) or z <= mass/3 < knot
        mu = link(z)
        assert mu == max(0, own)+weight*max(0, own+bias) and 1+mu**2 < 6
assert 1/sqrt(2*pi)*exp(-2) > 1/20
print('density floor 1/20; mean error denominator', 4*mass.denominator)

# Finite instances well into the asymptotic regime. Work in logs for the spike.
for k in (54, 60, 70):
    J = H = 2**k
    n = J**6
    t = log(n)
    assert (n.bit_length()-1)//6 == k
    D = 2*(J+1)+(H-2)*6+3
    assert D == 8*J-7
    E = n**(1/24)
    assert E >= weight and 5*J**-2 < 1 and H == min(J**(2//2), J)
    A = H*log(2*n)+log(2*(J+1))
    ll = -log(J)-2*A
    assert ll < log(0.5) and E**2/(H*log(2*n)) < 1 <= n
    R = 128**2*J**2*t
    eps = sqrt(R/n)
    rate = J*(H*t+log(J))/n+(H**-2+J**-2)**2
    assert eps**2 <= 128**2*rate and eps < 1
    K = 2*(J+1)+4*H
    common = log(eps)-log(2*J)-2*(H-1)*log(2)
    delta = common-log(H)-(H-1)*t
    omega = common-(H-1)*log(E)
    m1 = min(2*delta-log(2*A+2*log(16*J)), 2*omega-log(2*log(16*J)))
    log_m2 = 2*t-log(2*(R+log(2*K)))
    spike = -2*n**2
    assert spike < -4*J*t < m1 < 0 and log_m2 > 0

    # On the data event, (|Y|+1)^2 <= 2Y^2+2. The small box
    # maps [-1,1]^2 into itself; spike box mass dominates slab box mass.
    assert F(1, 4)*(2+1) <= 1
    evidence = -(6+1)*n-J-4*D  # log 2 < 1 and log 40 < 4
    assert -n-spike//2 > t  # standardized spike cutoff > n
    tail = 2*D-n**2//2-evidence
    assert tail < -n**2//4
    contrast = -n+(H-1)*log(2*n)
    assert contrast < log(mass/(2*J))
    a = mass/(4*J)
    d2 = -expm1(-float(a*a)/8)/(k*(k+1)*J)
    assert d2 > (4*eps)**2

    mesh = -8*J*t
    # Activation bound (3n)^h, input l1 <= 1. Propagate one mesh
    # perturbation per layer; use a two-sided grid and one-sided prior box.
    out = log(J)+J*log(3*n)+mesh
    assert out < log(eps) and t+out+log(4)+J*log(3*n) < -t
    grid = D*(log(3*n)-mesh)
    prior_cost = -J*ll+D*(log(20)-mesh)
    assert max(grid, prior_cost) < R/8
    # log(1-x) <= -x with x=9R/(2n): no rounding in n*x.
    x = 9*R/(2*n)
    assert 0 < x < 1 and log1p(-x) <= -x
    affinity_bound = -9*R/2
    assert affinity_bound+2*R+grid < -2*R
    far = -4*R+prior_cost+2
    # Upper bound on 1-q_j on the good data event.
    missing = log(2)+max(tail, far)
    # Ratio of the two bivariate Gaussian peaks is sigma0^2/sigma1^2.
    peak_ratio = (2//2)*spike
    # lambda/(1-lambda) < 1, so dropping it still gives an upper bound.
    assert ll-log1p(-exp(ll)) < 0
    map_bound = 6*n//2+peak_ratio
    assert missing < -R and map_bound < -n**2
    assert min(-missing, -map_bound) > log(2)
    selected = J if map_bound > log(0.5) else 0
    assert selected < J and 1-selected/J == 1
    print('k', k, 'E exponent 1/24, epsilon multiplier 128, d^2/eps^2', d2/eps**2,
          'log bounds scaled by R and n^2 for 1-q and qhat', missing/R, map_bound/n**2)
print('OK')
