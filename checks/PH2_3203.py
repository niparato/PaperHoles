from sympy import (Abs, Rational, Si, cos, diff, integrate, limit, oo, pi,
                   simplify, sin, sqrt, symbols, trigsimp)

p, k = 1, 2
lo, hi = -1, 1
angles = (-1, 1)
x = symbols('x', real=True)
r, t = symbols('r t', positive=True)
n = symbols('n', integer=True, nonnegative=True)
f = Rational(1, hi-lo)
g = f + x/t**3
assert lo < hi and k >= 2 and k >= p+1
assert all(a**2 == 1 for a in angles)
assert integrate(f, (x, lo, hi)) == 1
# The slices are affine; extrema occur at endpoints, with largest slope at t=2.
for a in angles:
    h = g.subs(x, a*x)
    assert integrate(h, (x, lo, hi)) == 1
    assert abs(diff(h, x).subs(t, 2)) <= 1 and diff(h, x, k) == 0
    for z in (lo, hi):
        v = h.subs({x:z, t:2})
        assert Rational(3,8) <= v <= Rational(5,8) and 1/v <= 3
assert 0 < f <= 3 and 1/f <= 3 and diff(f, x) == 0
d2 = sqrt(sum(integrate((g.subs(x, a*x)-f)**2, (x, lo, hi)) for a in angles))
assert simplify(d2 - 2/t**3/sqrt(3)) == 0 and d2.is_positive
l1 = 2*integrate(g-f, (x, 0, hi))
scale = len(angles)/(2*(2*pi)**p)
perturb = simplify(scale*2*t*l1)
assert perturb == 1/(pi*t**2) and limit(perturb, t, oo) == 0
print('d2, cutoff perturbation bound:', d2, perturb)

assert integrate(f*sin(r*x), (x, lo, hi)) == 0
ft = integrate(f*cos(r*x), (x, lo, hi))
assert ft == sin(r)/r
# Pair positive and negative frequencies in (5). Check the antiderivative.
A = (Si(t*(1+x))+Si(t*(1-x)))/(2*pi)
assert A.subs(t, 0) == 0
assert trigsimp(diff(A, t) - 2*scale*ft.subs(r,t)*cos(t*x)) == 0
edge = A.subs(x, hi)
assert simplify(diff(edge,t)-2*scale*ft.subs(r,t)*cos(t*hi)) == 0
# Plancherel: |N-1|^2 <= |D| times the squared L2 tail, using |sin| <= 1.
bound = (hi-lo)*2/(2*pi)*integrate(r**(-2), (r,t,oo))
assert limit(bound, t, oo) == 0
N_limit = integrate(f, (x,lo,hi))
gap = abs(f - abs(limit(edge,t,oo))/N_limit)
bias_rate = t**(-(k-p))
assert gap == Rational(1,4) and limit(gap/bias_rate,t,oo) == oo
assert limit(bias_rate+t**p*d2,t,oo) == 0
print('Fourier transform, endpoint, normalization limit, gap:', ft, edge, N_limit, gap)
print('bias rate:', bias_rate)
rn = pi/2+n*pi
M = symbols('M', positive=True)
lhs = simplify(Abs(ft.subs(r,rn)))
rhs = M/rn**k
assert simplify(lhs-1/rn) == 0 and limit(lhs/rhs,n,oo) == oo
print('H.3 pp. 46-47:', lhs, 'vs', rhs)
print('OK')
