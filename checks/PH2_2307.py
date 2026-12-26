from sympy import Rational, symbols, diff, simplify, limit, sqrt, expand

x, h = symbols('x h', real=True)
e, gamma = symbols('epsilon gamma', positive=True)
d = (1, -1)
T = len(d)
rho = kappa = nu = Rational(1, 2)


def cost(y):
    return y**2 / 2


def samples(y):
    return tuple(cost(y + e*j) for j in d)


def estimate(z):
    return sum(v*j/(2*e) for v, j in zip(z, d))


def norm2(z):
    return sum(v**2 for v in z)


grad = diff(cost(x), x)
mu = L = diff(grad, x)
assert mu == 1 and grad.subs(x, 0) == 0
assert expand(cost(x+h)-cost(x)-grad*h-mu*h**2/2) == 0
assert simplify(grad.subs(x, x+h)-grad-L*h) == 0
assert rho > 0 and 0 < kappa < 1 and 0 < nu < 2*mu*L/(mu+L)
error = simplify(estimate(samples(x))-grad)
assert error == 0 and error <= e*1
assert simplify(x-gamma*estimate(samples(x))-(1-gamma)*x) == 0
assert T == 2 and set(d) == {-1, 1}
for t in range(T):
    assert {d[i % T] for i in range(t, t+T)} == set(d)

y = [1]
z = [(cost(1), cost(1))]
r, V = [], []
for t in range(3):
    i = t % T
    fresh = samples(y[t])
    residual = tuple(a-b for a, b in zip(z[t], fresh))
    r.append(norm2(residual))
    V.append(y[t]**2 + r[t] + residual[1-i]**2)  # (20), (53), (55)
    if t < 2:
        stored = list(z[t])
        stored[i] = fresh[i]
        z.append(tuple(stored))
        update = estimate(stored)
        nominal = grad.subs(x, y[t]) + residual[1-i]*d[1-i]/(2*e)
        assert simplify(update-nominal) == 0
        y.append(expand(y[t]-gamma*update))

assert simplify(y[1]-(1-gamma*(Rational(1, 2)+e/4))) == 0
assert simplify(y[2]-y[1]+gamma*((1+e)**2-(y[1]-e)**2)/(4*e)) == 0
pole = limit(e*y[2], e, 0)
assert simplify(pole+gamma**2*(1-gamma/4)/4) == 0
assert (1-gamma/4).subs(gamma, 1) > 0 and diff(1-gamma/4, gamma) < 0
assert simplify(r[0]-2*e**2-e**4/2) == 0
assert limit(V[1], e, 0).is_finite
G, E = Rational(1, 100), Rational(1, 10**8)
assert 0 < G <= 1 and E > 0 and G*nu <= kappa
bound = (1-gamma*nu/T)*sqrt(T*(1+r[0]))+rho
assert simplify(limit(bound, e, 0)-(1-gamma/4)*sqrt(2)-rho) == 0


def at(expr):
    return expr.subs({gamma:G, e:E})


lhs, rhs = abs(at(y[2])), at(bound)
assert lhs > rhs
change = at(V[2]-V[1])
upper = at(-gamma*nu*y[1]**2-kappa*r[1])
assert change > 0 > upper
print('Equations (20), (22), (53), (55), p. 18 for (53), (55)')
print('gamma =', G, 'epsilon = 10^{-8} =', E)
for name, value in [('abs(x2)', lhs), ('bound', rhs), ('gap', lhs-rhs), ('V change', change), ('upper', upper)]:
    print(name, f'{value.evalf(30):.6f}')
print('OK')
