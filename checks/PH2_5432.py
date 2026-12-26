from sympy import (Symbol, cos, diff, exp, integrate, limit, log, oo, pi,
                   simplify, sin, symbols)

x, s = symbols('x s', real=True)
eps, tau = symbols('epsilon tau', positive=True)
a, b = 0, 1
lam = gamma = 1
assert a < b and lam > 0 and gamma > 0
V = 1 + x**2
p = exp(-V)
assert diff(V, x, 2) == 2 and diff(V, x).subs(x, a) == 0
lo, hi = (V.subs(x, t) for t in (a, b))
assert 0 < p.subs(x, b) <= p.subs(x, a) < 1
weight = exp(x**2)
assert weight.is_positive and a < b
normalizer = integrate(weight, (x, a, b))
Z = Symbol('Z', positive=True)
r = weight/Z
assert r.is_positive and integrate(r, (x, a, b)).subs(Z, normalizer) == 1
T = x
cost = integrate(r*(x-T)**2, (x, a, b))
variation = simplify(V-lam*(1+log(r)))  # choose zero self-transport potential
flux = r*(diff(variation, x)+2*gamma*(x-T))
assert cost == 0 and flux == 0 and diff(flux, x) == 0
assert all(flux.subs(x, t) == 0 for t in (a, b))
energy = simplify(variation+lam+gamma*cost)  # constant integrand against r
assert simplify(energy-1-log(Z)) == 0
print('Proposition 3.5, Definition 3.6, p. 4; (49), Steps 2 and 3, p. 15')
print('Z, stationary energy, flux:', normalizer, energy, flux)

h = 1/eps
assert integrate(h, (x, 0, eps)) == 1
entropy = integrate(h*log(h), (x, 0, eps))
assert simplify(entropy-log(1/eps)) == 0
diam2 = (b-a)**2
bound = hi + gamma*diam2 - lam*entropy
jko = bound + diam2/(2*tau)
for expr in (bound, jko):
    assert limit(expr, eps, 0, dir='+') == -oo
print('Energy and JKO upper bounds:', bound, jko)

v = sin(2*pi*x)/(2*pi)
Ts = x+s*v
jac = diff(Ts, x)
assert all(Ts.subs(x, t) == t for t in (a, b))
assert jac == 1+s*cos(2*pi*x)  # positive for |s| < 1
# Pull back the density and the optimal transport cost to the source.
delta = V.subs(x, Ts)-V + lam*log(jac) + gamma*(Ts-x)**2
first, second = [diff(delta, s, k).subs(s, 0) for k in (1, 2)]
assert simplify(r*first-diff(r*v, x)) == 0
assert simplify(second-(4*v**2-diff(v, x)**2)) == 0
# Z <= exp(max x^2) on this unit interval; bound v by its amplitude.
r_lower = exp(a**2)/((b-a)*exp(b**2))
positive = 4*v.coeff(sin(2*pi*x))**2
negative = r_lower*integrate(diff(v, x)**2, (x, a, b))
upper = positive-negative
assert upper < 0
print('Second derivative <=', positive, '-', negative, '< 0')
# Supporting line of u log u at 1 for the reversed sign.
u = Symbol('u', positive=True)
gap = u*log(u)-(u-1)
assert gap.subs(u, 1) == diff(gap, u).subs(u, 1) == 0
assert diff(gap, u, 2).is_positive and limit(gap, u, 0) >= 0
assert lo > 0 and gamma > 0
print('OK')
