from sympy import diff, expand, linsolve, solve, symbols

x, y, z, M = symbols('x y z M', nonnegative=True)
eta = symbols('eta', positive=True)
pi, b = 1, 0
assert 0 <= pi <= 1 and sum([pi]) == 1
f, rv, rc = z, z + 2, z + 1
for h in (f, rv, rc):
    assert h.is_polynomial(z) and h.is_nonnegative
    assert diff(h, z) == 1

s = pi * (b + f.subs(z, y))
e = pi * x
r = rv.subs(z, s)
c = rc.subs(z, e)
assert s == y and e == x and r.is_nonnegative and c.is_nonnegative
u = x*r - x**2/2
v = y*c - y**2/2
print('s, e:', s, e, 'Section 2.2 utilities:', u, v)
assert diff(u, x, 2) == diff(v, y, 2) == -1
bx, = solve(diff(u, x), x)
by, = solve(diff(v, y), y)
assert bx == r and by == c
residuals = (bx - x, by - y)
gap = expand(sum(residuals))
assert gap == 3 and not linsolve(residuals, (x, y))
print('best responses:', bx, by, 'sum of residuals:', gap)

# eta in (0,1]: the two nonnegative weights sum to one.
assert (1-eta).subs(eta, 1) == 0 and diff(1-eta, eta) < 0
xn = (1-eta)*x + eta*r
yn = (1-eta)*y + eta*c
assert (xn.subs({x:0, y:0}), yn.subs({x:0, y:0})) == (2*eta, eta)
drift = expand(xn + yn - x - y)
assert drift == 3*eta and drift.is_positive
print('increase per step:', drift)

corner = {x:M, y:M}
excess = tuple(d.subs(corner) for d in residuals)
assert excess == (2, 1)
gains = (u.subs(x, bx) - u, v.subs(y, by) - v)
assert all(expand(g.subs(corner)).is_positive for g in gains)
print('Appendix B.2 (p. 13): best responses exceed cap by', excess)
print('OK')
