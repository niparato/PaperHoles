from fractions import Fraction as Q
from math import pi, sin, sqrt


def mul(z, w):
    return (z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0])


def power(z, n):
    r = (Q(1), Q(0))
    for _ in range(n):
        r = mul(r, z)
    return r


def norm2(z):
    return z[0]**2 + z[1]**2


def q(t):
    return t**5 + 6*t**4 + 15*t**3 + 2*t**2 + 285*t - 264

# The real matrix a I + b J represents the complex number a+ib.
a, b = Q(7, 25), Q(24, 25)
alpha, gamma, L, k = Q(1, 10), Q(9, 10), Q(1), 6
h = (a, b)
assert norm2(h) == 1  # determinant, H^T H, normality and Lipschitz norm
assert a > 0  # symmetric part
assert k >= 2 and 0 < alpha < 1-Q(1, k) and 0 < gamma <= 1
# q has strictly positive nonconstant coefficients, hence is increasing on [0,infinity).
coefficients = [1, 6, 15, 2, 285]
assert all(c > 0 for c in coefficients)
t = (gamma*L)**2
assert q(t) < 0
# Verify the polynomial identity from the definition by exact polynomial arithmetic.
def pmul(p, r):
    out = [Q(0)]*(len(p)+len(r)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(r):
            out[i+j] += x*y
    return out
# Expand complex coefficients as pairs of rationals.
poly = [(Q(1), Q(0))]
for _ in range(k):
    nxt = [(Q(0), Q(0)) for _ in range(len(poly)+1)]
    for i, z in enumerate(poly):
        for j, w in enumerate([(Q(1), Q(0)), (Q(0), Q(-1))]):
            v = mul(z, w)
            nxt[i+j] = (nxt[i+j][0]+v[0], nxt[i+j][1]+v[1])
    poly = nxt
poly = [(alpha*x, alpha*y) for x, y in poly]
poly[0] = (poly[0][0]+1-alpha, poly[0][1])
real = [z[0] for z in poly]
imag = [z[1] for z in poly]
squared = [x+y for x,y in zip(pmul(real, real), pmul(imag, imag))]
squared[0] -= 1
expected = [Q(0)]*13
for i, coefficient in enumerate([-264, 285, 2, 15, 6, 1]):
    expected[2*i+2] = Q(coefficient, 100)
assert squared == expected
z = (1-gamma*a, -gamma*b)
w = power(z, k)
pval = (1-alpha+alpha*w[0], alpha*w[1])
n = norm2(pval)
assert n == Q(320981373747028901, 312500000000000000) and n > 1
# The rotational supremum is exactly one: the polynomial is nonpositive on the interval and is zero at c=0.
assert q(t) < 0 and squared[0] == 0
print('H: 7/25 24/25; f: 7/50 24/25; k=6 alpha=1/10 gamma=9/10')
print('q coefficients:', coefficients, -264, 'q(81/100)=', q(t), 'gamma L =', float(gamma*L))
print('P^T P:', n, 'norm about', format(sqrt(float(n)), '.8f'))
print('rotational supremum:', 1, 'proof multiplier:', format(sqrt(float(n)), '.8f'))
# Average of T iterates: (P^T-I)(P-I)^{-1} z_0 / T, so its norm is at least (|P|^T-1)/(T|P-I|).
# With y'=0 and x'=0 its primal-dual gap is at least f(x,0)-f(0,y) = 7/50 times the squared norm.
mu = complex(float(pval[0]), float(pval[1]))
for T in (100, 1000, 2000):
    mean = abs(sum(mu**s for s in range(T)))/T
    low = (abs(mu)**T-1)/(T*abs(mu-1))
    assert mean >= low*(1-1e-9)
    print('T =', T, 'norm of the average iterate:', format(mean, '.3g'), 'lower bound:', format(low, '.3g'),
          'gap at least:', format(7/50*mean**2, '.3g'))
# Bounded pure rotation at equality. J(x,y)=(y,-x).
h = (Q(0), Q(1))
k, alpha, gamma, L = 2, Q(2, 5), Q(1), Q(1)
assert h[0] == 0 and norm2(h) == L**2 == 1
assert k >= 2 and 0 < alpha < 1-Q(1, k) and gamma > 0
# (1-alpha)+alpha*(1-ic)^2 has parts 1-alpha*c^2 and -2*alpha*c.
c2, c4 = -2*alpha + 4*alpha**2, alpha**2
assert c4 == -c2 == Q(4, 25)
assert (gamma*L)**2 == -c2/c4 == 1
gd = (1-gamma*h[0], -gamma*h[1])
w = power(gd, k)
p = (1-alpha+alpha*w[0], alpha*w[1])
assert p == (Q(3, 5), -Q(4, 5)) and norm2(p) == 1
r2 = norm2((Q(1, 4), Q(0)))
assert r2 * norm2((p[0]-1, p[1])) > 0
assert norm2(gd) == 2 and r2 * norm2(w) == Q(1, 2)**2 < 1
print('Rotation: c^2, c^4 coefficients:', c2, c4, 'LA step:', p[0], p[1])
# Repair: 1/(gamma L) > 1/(2 sin(pi/k)) + sqrt((k^2-1)/(12((1-alpha)k-1))).
def new_bound(k, alpha):
    return 1/(1/(2*sin(pi/k)) + sqrt((k*k-1)/(12*((1-alpha)*k-1))))


# The printed threshold for k=6, alpha=1/10 is the square root of the only positive root of q.
lo, hi = 0.9, 1.0
assert q(lo**2) < 0 < q(hi**2)
for _ in range(50):
    mid = (lo+hi)/2
    lo, hi = (mid, hi) if q(mid**2) < 0 else (lo, mid)
print('k=6 alpha=1/10: printed threshold about', format(lo, '.2f'), 'new bound about', format(new_bound(6, 0.1), '.2f'))


# Both inequalities of the repair on a nonlinear monotone map with zero 0 and Lipschitz constant at most 1.
def F(v):
    x, y = v
    return ((x+sin(x))/4 + y/2, (y+sin(y))/4 - x/2)


tested = 0
for k in range(2, 31):
    for alpha in (0.1, 0.3, 0.5, 0.9):
        if alpha >= 1-1/k:
            continue
        g = 0.99*new_bound(k, alpha)
        for start in ((0.1, 0.0), (1.0, 2.0), (-3.0, 5.0), (30.0, -7.0)):
            points, values = [start], []
            for _ in range(k):
                values.append(F(points[-1]))
                points.append(tuple(c - g*d for c, d in zip(points[-1], values[-1])))
            S = [sum(c) for c in zip(*values)]
            size = sqrt(norm2(S))
            spread = sqrt(sum(norm2((v[0]-S[0]/k, v[1]-S[1]/k)) for v in values))
            assert spread <= g*(spread/(2*sin(pi/k)) + size*sqrt((k*k-1)/(12*k))) + 1e-12
            assert (1-alpha-1/k)*size**2 > spread**2
            new = [(1-alpha)*c + alpha*d for c, d in zip(start, points[-1])]
            assert norm2(new) < norm2(start)
            tested += 1
print('new bound: the inequality for Q and the decrease of the distance hold in', tested, 'test cases')
print('OK')
