import sympy as sp

A, eps = 32, 36
s, t, x, u, q = sp.symbols('s t x u q', real=True)
z = sp.Symbol('z', positive=True)
# Coefficients of the two independent standard normals in (1).
c = sp.Matrix([sp.cos(sp.pi*t/2), sp.sin(sp.pi*t/2)])
assert c.subs(t, 0) == sp.Matrix([1, 0])
assert c.subs(t, 1) == sp.Matrix([0, 1])
for f in c:
    assert sp.calculus.util.function_range(f, t, sp.Interval(0, 1)) == sp.Interval(0, 1)
dc = c.diff(t)
assert sp.trigsimp(c.dot(c)) == 1
b = sp.trigsimp(c.dot(dc)/c.dot(c))*x  # Gaussian regression
assert b == 0
Q = 1-sp.exp(-A)
assert 0 < Q < 1
F = -sp.log(1-q*u)-q*u
v = sp.limit(F/u, u, 0)
assert F.subs(u, 0) == F.diff(u).subs(u, 0) == v == b
L = abs(v.diff(x))
X = x + (t-s)*(F/u).subs(u, t-s)
assert X.subs(t, s) == x and X.diff(x) == 1
Lb = sp.integrate(sp.trigsimp(dc.dot(dc)) + v**2, (t, 0, 1))
assert Lb == sp.pi**2/4
rL = (X.diff(t)-v).subs(t, s+u)
rE = (X.diff(s)+X.diff(x)*v).subs(t, s+u)
assert sp.simplify(rL-F.diff(u)) == sp.simplify(rE+rL) == 0
# At fixed u=t-s the s interval has length 1-u. Substitute z=1-qu.
area = sp.integrate(rL**2, (s, 0, 1-u))
g = sp.cancel(area.subs(u, (1-z)/q)/q)
G = sp.integrate(sp.expand(g), z)
assert sp.cancel(G.diff(z)-g) == 0
D = sp.simplify((G.subs(z, 1)-G.subs(z, sp.exp(-A))).subs(q, Q))
assert sp.simplify(D-((3-2*Q)*A-3*Q+Q**2/2)) == 0
loss = Lb+D
assert 0 < D < loss < eps
shift = sp.simplify(X.subs({s: 0, t: 1, q: Q})-x)
assert shift == A-Q
w2 = shift**2
edge = sp.cancel(rL.subs(u, (1-z)/q)**2/q)
boundary = sp.integrate(edge, (z, sp.exp(-A), 1)).subs(q, Q)
assert boundary > w2 > eps
assert sp.simplify(rL.diff(u)-q**2/(1-q*u)**2) == 0
bounds = [4*sp.exp(1+2*L)*eps, 2*sp.E*(1+sp.exp(2*L))*eps]
steps = [sp.exp(1+2*L)*eps, sp.E*eps]
for bound, step in zip(bounds, steps):
    assert step == sp.E*eps and bound == 4*step
    assert step < bound < (A-1)**2 < w2
print('Proposition 2.4 (16), (17): A =', A, 'epsilon =', eps)
print('(12) + (13) or (14):', format(loss.evalf(30), '.7f'))
print('W2 squared >', (A-1)**2, 'bound:', format(bounds[0].evalf(30), '.6f'))
print('p. 29 (80), (84):', w2.evalf(25), '>', steps[0])
print('OK')
