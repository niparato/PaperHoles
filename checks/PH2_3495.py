import sympy as s

n, delta = 10000, s.Rational(1, 4)
lam, sigma, v, c = 2, 1, 1, 1
mu = s.Rational(3, 2)
a, y, z = s.symbols('theta y z', real=True)
t, h = s.symbols('t h', positive=True)
f = a**4  # positive half-line; zero otherwise, independent of input
assert f.subs(a, mu**s.Rational(1, 4)) == mu
assert n > 0 and lam > 0 and sigma > 0 and 0 < delta < 1
print('n, delta:', n, delta)
for k in range(4):
    assert s.diff(f, a, k).subs(a, 0) == 0
for p in (s.S.Zero, f):
    loss = (p-mu-sigma*z)**2/2
    assert s.diff(loss, a, z) == -s.diff(p, a)
    # The response enters the loss difference affinely, so average it first.
    D = s.expand((loss-loss.subs(a, 0)).subs(z, y-mu) + lam*a**2/2)
    assert s.diff(D, a).subs(a, 0) == 0
    assert s.diff(D, a, 2).subs(a, 0) == lam
    if p == 0:
        assert D == a**2

d = D.subs(a, s.sqrt(t))
assert s.expand(d-t*(t-1)**2*(t+2)/2-(mu-y)*t**2) == 0
assert d.subs(t, 1) == mu-y and s.limit(d, t, s.oo) == s.oo
branch, = s.solve(s.diff(d, t), y)
branch = branch.expand()
assert branch == t**2+1/(2*t)
assert s.simplify(d.subs(y, branch)-t*(1-t**3)/2) == 0
assert branch.subs(t, 1) == mu and s.limit(branch, t, s.oo) == s.oo
assert s.cancel(s.diff(branch, t).subs(t, 1+h)).is_positive
print('tie factorization, stationary y:', s.factor(d.subs(y, mu)), branch)
H = s.diff(D, a, 2).subs(a, s.sqrt(t)).subs(y, branch).expand()
assert H == 16*t**3-4 and H.subs(t, 1+h).expand() - 12 > 0
fp = s.diff(f, a)
assert (fp.subs(a, 0)**2/lam)**2 == 0
W = (fp.subs(a, s.sqrt(t))**2/H)**2
width = W.subs(t, 1)
assert s.cancel(s.diff(W, t).subs(t, 1+h)).is_negative
assert s.limit(W, t, s.oo) > 0 and width == s.Rational(16, 9)
variance_factor = width**2/4
assert variance_factor < v**2 and c > 0
print('H, lower endpoint, W, width, Hoeffding factor:', H, H.subs(t, 1), W, width, variance_factor)

# Independent Gaussian coordinates give this variance and equal half masses.
var = n*(s.S(sigma)/n)**2
half = s.integrate(s.exp(-z**2/(2*var))/s.sqrt(2*s.pi*var), (z, 0, s.oo))
assert var == s.S.One/n and half == 1-half
F = f.subs(a, s.sqrt(t))
ratio = s.cancel((branch-mu)/(F-1))
assert s.simplify(ratio-1+1/(2*t*(t+1))) == 0
assert s.diff(ratio, t).factor().is_positive
slope = ratio.subs(t, 1)
assert slope == s.Rational(3, 4)
# Symmetry and Cauchy-Schwarz bound the positive part by half the RMS.
mean_hi = half + half*s.sqrt(var)/slope
gap = min(half, 1-mean_hi)
assert mean_hi == s.Rational(38, 75) and gap == s.Rational(37, 75)
print('variance, slope, mean upper bound, gap:', var, slope, mean_hi, gap)

# Exact bounds: pi < 22/7, and exp(9/4) > 8 by its Taylor polynomial.
pi2, r = 10, s.Rational(9, 4)
assert s.pi < s.Rational(22, 7) and s.Rational(22, 7)**2 < pi2
assert s.E < 2/delta < sum(r**k/s.factorial(k) for k in range(6))
rad = pi2*r*width
assert r**s.Rational(3, 4) < r and rad < 7**2
rest = 6*r*s.sqrt(v) + 9*r*s.sqrt(c)
B_hi = sigma*(7+rest)/s.sqrt(n)
assert B_hi == s.Rational(163, 400) and B_hi < gap
print('pi squared bound, log argument and bound:', pi2, 2/delta, r)
print('radicand, denominator, B upper bound, margin:', rad, s.sqrt(n), B_hi, gap-B_hi)
prob = half*int(bool(half > B_hi)) + half*int(bool(1-mean_hi > B_hi))
assert prob > delta
print('tail, claimed bound, excess:', prob, delta, prob-delta)

# At zero noise, perturb all coordinates by branch(1+h)-mu.
shift = s.factor(branch.subs(t, 1+h)-mu)
assert shift.is_positive and s.limit(shift, h, 0) == 0
local = f.subs(a, 0)
selected = s.limit(F.subs(t, 1+h), h, 0)
assert selected != local and s.limit((F.subs(t, 1+h)-local)/shift, h, 0) == s.oo
print('Lemma 7 (p. 15): local and selected limits:', local, selected)
print('Lemma 10 (p. 16), applied on p. 17 in Theorem 6 (p. 14)')
print('OK')
