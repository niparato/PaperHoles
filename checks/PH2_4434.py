from itertools import combinations
from sympy import E, Rational as R, diff, exp, integrate, simplify, solve_univariate_inequality, symbols

x, u, a, b = symbols('x u a b', real=True)
# Independent uniforms: X = U, with one private noise per output.
laws = {u: (0, 1), a: (-R(1, 8), R(1, 8)), b: (-R(1, 8), R(1, 8))}
assert all(lo < hi for lo, hi in laws.values())


def mean(expr, noise):
    lo, hi = laws[noise]
    return simplify(integrate(expr, (noise, lo, hi)) / (hi - lo))


rho = (exp(x) - 1) / (E - 1)
y = (R(1, 4) + x/2 + a, R(3, 4) - rho/2 + b)
parents = [f.free_symbols - laws.keys() for f in y]
assert parents == [{x}, {x}]
shocks = [{u}] + [f.free_symbols & laws.keys() for f in y]
assert all(s.isdisjoint(t) for s, t in combinations(shocks, 2))
# Both outputs are sinks, with no confounding edges, so their border is their parents.
border = set.union(*parents)
treatments = {x}
empty = set()
assert not (border - treatments)  # no non-manipulative parents
assert border == treatments and border != empty
actions = [set(s) for k in range(len(treatments)+1) for s in combinations(treatments, k)]
assert empty in actions and not any(s < empty for s in actions)
assert [s for s in actions if s != empty] == [border]
assert diff(rho, x).is_positive and diff(rho, x, 2).is_positive
assert [rho.subs(x, v) for v in laws[u]] == [0, 1]
fixed = tuple(mean(f, n) for f, n in zip(y, (a, b)))
assert diff(fixed[0], x).is_positive and diff(fixed[1], x).is_negative
for f, n in zip(y, (a, b)):
    corners = [f.subs({x: v, n: w}) for v in laws[u] for w in laws[n]]
    assert (min(corners), max(corners)) == (R(1, 8), R(7, 8))

natural = tuple(mean(f.subs(x, u), u) for f in fixed)
rbar = mean(rho.subs(x, u), u)
assert simplify(rbar - (E-2)/(E-1)) == 0
assert natural[0] == R(1, 2) and simplify(natural[1] - (R(3, 4)-rbar/2)) == 0
cut = mean(u, u)
assert laws[u][0] < cut < laws[u][1]
assert solve_univariate_inequality(fixed[0] <= natural[0], x) == (x <= cut)
# The decreasing second objective is smallest at this right endpoint.
conditional = tuple(simplify(f.subs(x, cut)) for f in fixed)
gap = simplify(conditional[1] - natural[1])
assert conditional[0] == natural[0] and gap > 0
assert simplify(gap - (rbar - rho.subs(x, cut))/2) == 0

# Repair: {X} is minimal too, as X = 0 changes the means, so keeping all minimal sets saves no search here.
assert fixed[0].subs(x, 0) != natural[0]
# Two treatments X1 = v and X2 = w on [0, 1]: the empty set and the parent set are not enough.
v, w = symbols('v w', nonnegative=True)
laws.update({v: (0, 1), w: (0, 1)})


def means(*free):  # average over the noises and over the treatments that are not fixed
    out = mean(v + w + a, a), mean(v - w**2 + b, b)
    for s in free:
        out = tuple(mean(f, s) for f in out)
    return out


assert all(diff(f, v) == 1 for f in means(w))  # X1 = 0 is best for both outputs
best = tuple(f.subs(v, 0) for f in means(w))
nothing = means(v, w)
assert best == (R(1, 2), -R(1, 3)) and nothing[0] == 1
for first, second in (means(v), means()):  # X2 = w is fixed, X1 is free or fixed
    r = simplify(first - w)
    assert r.is_nonnegative and simplify(second - (r - w**2)) == 0
# So w > 1/2 gives first > 1/2, and w <= 1/2 gives second >= -1/4.
bound = -best[0]**2
assert bound == -R(1, 4) and bound > best[1]
print('Definitions 4.1, 4.3; Proposition 4.4 (p. 5); Theorem 4.8, Corollary 4.9 (p. 6)')
print('border:', border, 'fixed:', fixed, 'natural:', natural)
print('E[X] =', cut, 'E[rho(X)] =', rbar, 'rho(E[X]) =', rho.subs(x, cut))
print('(11) p. 13 and (27) p. 16:', conditional[1])
print('(12) p. 13 and (28) p. 16:', natural[1])
print('Minimum excess:', gap, 'about', format(float(gap), '.10f'))
print('Two treatments: X1 = 0 gives', best, 'and doing nothing gives', nothing)
print('X2 fixed: first mean above', best[0], 'or second mean at least', bound)
print('OK')
