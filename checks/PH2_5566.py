from sympy import Symbol, exp, integrate, limit, log, oo, simplify, sqrt

k = Symbol('k', positive=True, integer=True)
t = Symbol('t')
phi = C = 1
R = C * phi
assert integrate(phi**2, (t, 0, 1)) == 1
assert integrate(phi * R, (t, 0, 1)) == C and C**2 > 0
b = sqrt(1 - k**-2)
groups = [(k**2, k**-2), (k**10, b*k**-5)]


def moment(p):
    return sum(n*x**p for n, x in groups)


def at_inf(expr):
    return limit(expr, k, oo)


N = moment(0)
rho = k**2/N
s = simplify(N*rho)
h = groups[0][1]
assert N == k**10 + k**2 and simplify(N-s).is_positive
assert rho.is_positive and s == k**2
assert simplify(moment(2)) == 1
# For k >= 2, 0 < b < 1 and the light/heavy ratio is b/k^3.
assert (1-k**-2).subs(k, 2) > 0 and (1-b**2).simplify().is_positive
assert simplify(groups[1][1]/h - b/k**3) == 0
assert at_inf(s/log(N)**3) == oo
assert at_inf(h**2*s/log(N)) == 0
rate = 1/sqrt(s)
assert rate == 1/k and at_inf(rate) == 0
print('Theorem 4.1 (p. 6), Appendix B (p. 22)')
print('N =', N, 'rate =', rate)

A = moment(1)
assert simplify(A - (1+b*k**5)) == 0
# Constant intensities integrated against the single basis function.
actual = integrate(phi*rho*R*h**2, (t, 0, 1))
appendix = s*C*h**2
assert simplify(appendix/actual) == N and at_inf(appendix/actual) == oo
print('first entry, theorem vs appendix:', actual, appendix)
mu = rho*R*A**2
assert at_inf(mu/k**2) == 1 and at_inf(exp(-mu)) == 0
# Each nonzero row costs at least one count. Markov at any fixed threshold.
assert at_inf(h**2*mu) == 0
print('total mean / k^2 ->', at_inf(mu/k**2), 'expected support mass bound ->', at_inf(h**2*mu))

m = sum(n*s*h*x for n, x in groups)
assert simplify(m-A) == 0 and at_inf(m/k**5) == 1
assert at_inf(1/m) == 0  # variance of W/m
# Sum squared means and variances of the independent-entry column projections.
energy = 0
for n, y in groups:
    mean = sum(r*x*(s*x*y) for r, x in groups)
    var = sum(r*x**2*(s*x*y) for r, x in groups)
    energy += n*(mean**2 + var)
assert simplify(moment(3) - (k**-4+b**3*k**-5)) == 0
assert simplify(energy - s**2 - s*A*moment(3)) == 0
assert at_inf(energy/k**4) == 1 and at_inf(energy/m) == 0
# On W >= m/2 the squared overlap is at most twice the projection energy / m.
assert at_inf(2*energy/m) == 0
assert at_inf((sqrt(m/2)-s)/sqrt(s)) == oo
print('appendix: m / k^5 ->', at_inf(m/k**5), 'energy / m ->', at_inf(energy/m))
a = Symbol('a', positive=True)
distance = limit(sqrt(2-2*a), a, 0, dir='+')
assert distance == sqrt(2) and at_inf(distance/rate) == oo
print('aligned distance ->', distance)
print('OK')
