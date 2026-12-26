from sympy import Rational, diff, exp, log, simplify, solve, symbols

theta = symbols('theta', real=True)
w = symbols('w', positive=True)
phi = -log(w)
alpha, lam, current = Rational(1, 4), 1, 0
inner_batch = [((1, 0, 0), 0)]
outer_batch = [((1, 0, 1), 1)]
strong, weak = (1, 0, 2), (0, 2, 2)
assert len(inner_batch) == len(outer_batch) == 1
assert inner_batch[0][0] != outer_batch[0][0] and strong != weak
assert alpha > 0 and lam > 0


def f(x):
    return theta*x[0] + x[1]


def supervised(batch):
    return sum((y - f(x))**2 for x, y in batch)


r, pseudo = f(strong), f(weak)
assert r == theta and pseudo == 2
z = 0*r + 0*pseudo + phi
variance = exp(z)
assert variance.is_positive and 1/variance == w
inner = supervised(inner_batch) + lam*((pseudo-r)**2/variance + z)
outer = supervised(outer_batch)
assert inner == theta**2 + w*(2-theta)**2 - log(w)
assert simplify(outer-(theta-1)**2) == 0
slope = diff(inner, theta)
curvature = diff(slope, theta)
assert curvature == 2*(1+w) and curvature.is_positive
best, = solve(slope, theta)
assert simplify(best - 2*w/(1+w)) == 0
exact = simplify(outer.subs(theta, best))
assert simplify(exact - ((w-1)/(w+1))**2) == 0
a, b = slope.subs(theta, current), diff(outer, theta).subs(theta, current)
assert a == -4*w and b == -2
alignment = -a*b
step = current-alpha*a
assert step == w
one = outer.subs(theta, step).expand()
linear = outer.subs(theta, current) + alpha*alignment
assert one == 1-2*w+w**2 and linear == 1-2*w
assert one-linear == w**2 and diff(alignment, w).is_negative
assert solve(exact, w) == solve(one, w) == [1]
# repair: phi-gradient of the one-step loss (w = exp(-phi), so dw/dphi = -w), g held fixed
g = symbols('g', real=True)
ahead = diff(outer, theta).subs(theta, step)
update = -w*diff(one, w)
frozen = (-alpha * -w*diff(a*g, w)).subs(g, ahead)
assert simplify(update - frozen) == 0
print('Appendix A.1, p. 15, equations (15), (16), (17)')
print('inner, outer, optimum, exact:', inner, outer, best, exact)
print('gradients, alignment, step, one-step loss, linearization:', a, b, alignment, step, one, linear)
print('repair, both sides:', update.expand(), frozen.expand())
for weight, expected in [(1, (0, 0, -8, -1)),
                         (Rational(3, 2), (Rational(1, 25), Rational(1, 4), -12, -2))]:
    assert weight > 0
    values = tuple(expr.subs(w, weight) for expr in (exact, one, alignment, linear))
    assert values == expected and values[1] != values[3]
    print(weight, *values)
    if weight == 1:
        baseline = values
assert values[0] > baseline[0] and values[1] > baseline[1] and values[2] < baseline[2]
print('OK')
