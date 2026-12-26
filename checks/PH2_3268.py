from sympy import (E, Rational as R, S, exp, expand, factorial, integrate, limit, log,
                   oo, pi, simplify, sqrt, symbols)

h, sigma, c, r, u, K = symbols('h sigma c r u K', positive=True)
x = symbols('x', real=True)
d = T = 1
k = 2
delta = R(1, 4)
J = range(4)
p = [R(1, 4), 0, R(3, 4), 0]
q = [0, R(3, 4), 0, R(1, 4)]
left = [j*h for j in J]
right = [a+1 for a in left]
# Linear inequalities on 0 < h < 1/3 can be checked at the endpoints.
def positive(f):
    lo, hi = f.subs(h, 0), f.subs(h, R(1, 3))
    return min(lo, hi) >= 0 and max(lo, hi) > 0

for w in (p, q):
    assert min(w) >= 0 and sum(w) == 1
    i, j = [j for j in J if w[j]]
    assert len([v for v in w if v]) == k and positive(right[i]-left[j])
    assert all(right[j]-left[j] >= T for j in J)
assert 0 < delta < R(1, 2) and sigma.is_positive
edges = left + right
heights, masses = [], []
D = 0
for t, (a, b) in enumerate(zip(edges, edges[1:])):
    assert positive(b-a)
    value = sum((p[j]-q[j])/(right[j]-left[j]) for j in J if j <= t < j+4)
    if value:
        heights.append(value)
        masses.append(value*(b-a))
        D += value**2*(b-a)
assert heights == [R(i, 4) for i in (1,-2,1,-1,2,-1)] and D == 3*h/4
actual = sum(masses)**2/pi
diagonal = sum(m**2 for m in masses)/pi
assert actual == 0 and diagonal == 3*h**2/(4*pi) and diagonal > actual
print('Claim 3.1, (96) p. 32, (115) p. 36:', actual, diagonal)
print('heights:', heights, 'D:', D)

A = [4*(p[j]-q[j]) for j in J]
assert A == [1,-3,3,-1]
factor = 1/(4**2*q[1])
assert factor == R(1,12)
# g_i*g_j/g_1 is a normalized shifted Gaussian times a constant.
def exponent(mu):
    return -(x-mu)**2/(2*sigma**2)

bound = 0
for i in J:
    for j in J:
        shift = left[i]+left[j]-left[1]
        rem = simplify(exponent(left[i])+exponent(left[j])-exponent(left[1])-exponent(shift))
        assert rem == (i-1)*(j-1)*h**2/sigma**2
        bound += factor*A[i]*A[j]*exp(simplify(rem*sigma**2/h**2)*u)
moments = [sum(A[j]*(j-1)**m for j in J) for m in J]
assert moments == [0,0,0,-6]
for m in J:
    assert bound.diff(u,m).subs(u,0)/factorial(m) == factor*moments[m]**2/factorial(m)
print('prefactor:', factor, 'moments:', moments, 'bound:', bound.series(u,0,4))

volume = integrate(1, (x,-1,1))
scale = 24*sqrt(volume)/T*(pi*c*k*sqrt(d))**R(d,2)
eps = h/(8*scale)
error = scale*eps
assert scale == 48*sqrt(pi*c) and eps.is_positive and error == h/8 < D/4
print('scale:', scale, 'epsilon denominator:', 8*scale)
required_tv = 1-2*delta
assert required_tv == R(1,2)
# log(1+chi^2) <= chi^2; compare required n with any fixed rate multiplier K.
lead = limit(bound/u**3, u, 0)
assert lead == R(1,2)
needed = log(1+4*required_tv**2)*sigma**6/lead
claimed = K*d**2*k/eps**2*log(r*d*k*sigma/(eps*delta))**2
assert needed > 0 and limit(claimed*h**6/needed, h, 0) == 0
print('Proposition 3.2 (24 prefactor):', error, 'TV required:', required_tv)
print('n lower bound asymptotic:', needed/h**6, 'vs', claimed, 'Theorem 2.10')

# Disjoint components: uniform on [-2,0] u [h,2+h] and on [-2,-h] u [0,2+h], 0 < h <= 1.
y, s = symbols('y s', real=True)
pair = [[(-2, 0), (h, 2+h)], [(-2, -h), (0, 2+h)]]
for parts in pair:
    assert simplify(sum(b-a for a, b in parts)) == 4      # height 1/4, weights (b-a)/4
    assert parts[1][0]-parts[0][1] == h                   # the two intervals are disjoint
    assert all(S(b-a).subs(h, v) >= T for a, b in parts for v in (0, 1))
ends = [-2, -h, 0, h, 2+h]                                # same order for every 0 < h <= 1
def height(parts, a, b):
    m = S(a+b).subs(h, R(1, 2))/2
    return R(int(any(S(lo).subs(h, R(1, 2)) < m < S(hi).subs(h, R(1, 2)) for lo, hi in parts)), 4)
steps = [height(pair[0], a, b)-height(pair[1], a, b) for a, b in zip(ends, ends[1:])]
D2 = simplify(sum(v**2*(b-a) for v, a, b in zip(steps, ends, ends[1:])))
assert steps == [0, R(1, 4), -R(1, 4), 0] and D2 == h/8
# phi(y+-s)/phi(y) = exp(-s^2/(2 sigma^2)) exp(-+ y s/sigma^2), so with 0 < s < h
#   |P-Q| <= (h/2) phi(y) sinh(h|y|/sigma^2)   and   Q >= (1/4) exp(-2/sigma^2) phi(y),
# the latter from [0,2] for y >= 0 and from [-2,-h] (length >= 1) for y <= 0.
for sign in (1, -1):
    assert expand(((y+sign*s)**2-y**2-s**2)/(2*sigma**2)-sign*y*s/sigma**2) == 0
phi = exp(-y**2/(2*sigma**2))/(sigma*sqrt(2*pi))
sinh2 = (exp(2*h*y/sigma**2)+exp(-2*h*y/sigma**2)-2)/4
chi2 = h**2*exp(2/sigma**2)*integrate(expand(phi*sinh2), (y, -oo, oo))
assert simplify(chi2-h**2*exp(2/sigma**2)*(exp(2*h**2/sigma**2)-1)/2) == 0
lead2 = limit(chi2/h**4, h, 0)
assert simplify(lead2-exp(2/sigma**2)/sigma**2) == 0
eps2 = h/(33*scale)                                       # promised squared error h/33 < D2/4
assert scale*eps2 < D2/4
claimed2 = K*d**2*k/eps2**2*log(r*d*k*sigma/(eps2*delta))**2
assert limit(claimed2*h**4, h, 0) == 0
print('disjoint components: D:', D2, 'chi^2 bound / h^4 ->', lead2)

# Weaker bound for d = 1: (28) with alpha = 1/sigma, at most 4m exponentials for m-mixtures.
m, e = symbols('m epsilon', positive=True)
low = 24*e/exp(-sigma**2*(1/sigma)**2/2)
assert simplify(low-24*sqrt(E)*e) == 0
# energy up to W is of order e^2 W^(2(4m-2)+1), beyond W of order 1/W, and W = e^(-1/(4m-1))
assert simplify(2-(2*(4*m-2)+1)/(4*m-1)-1/(4*m-1)) == 0
print('(28) p. 19:', low, 'for |w| <= 1/sigma; squared error of order epsilon^', 1/(4*m-1))
print('OK')
