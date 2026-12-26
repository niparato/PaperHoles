from itertools import product
from sympy import Matrix, trigsimp, cos, diff, expand, hessian, pi, prod, sin, symbols

print('Theorem 3.1 (p. 5), Theorem B.2, Case 2 (p. 14)')
x, y, z, eta = symbols('x y z eta', real=True)
params = (x, y, z)
origin = dict.fromkeys(params, 0)
gamma = 0
assert 0 <= gamma < 1
means = (sin(x), sin(y), cos(y), sin(z))
for m in means:
    assert m.func in (sin, cos) and m.args[0].is_real  # hence both sign probabilities lie in [0,1]
mass = 0
v1 = v2 = 0
outcomes = set()
for signs in product((-1, 1), repeat=4):
    a, b, c, d = signs
    p = prod((1 + s*m)/2 for s, m in zip(signs, means))
    r1 = a + b - 3*d
    r2 = 2*(1 - a + c - d) - r1
    outcomes.add((r1, r2))
    mass += p
    v1 += p*r1
    v2 += p*r2
assert expand(mass) == 1
assert any(a != b for a,b in outcomes) and len({a+b for a,b in outcomes}) > 1
v1, v2 = expand(v1), expand(v2)
C = expand((v1 + v2)/2)
assert v1 == sin(x)+sin(y)-3*sin(z) and C == 1-sin(x)+cos(y)-sin(z)
values = (v1, C, v2)
assert tuple(f.subs(origin) for f in values) == (0, 2, 4)
for f in values:
    H = hessian(f, params)
    assert H.is_diagonal()
    bounds = []
    for entry in H.diagonal():
        coeffs = [entry.coeff(m) for m in means]
        assert entry == sum(k*m for k,m in zip(coeffs, means))
        bounds.append(sum(abs(k) for k in coeffs))
    assert max(bounds) <= 3
    print(f, 'at origin:', f.subs(origin), 'Hessian bounds:', bounds)

directions = []
for own, block in [(v1, (x,y)), (v2, (z,))]:
    u, v = [Matrix([diff(f,t).subs(origin) for t in block]) for f in (own,C)]
    assert u.dot(v) == -1
    low, high = (u,v) if own.subs(origin) <= C.subs(origin) else (v,u)
    g = low - low.dot(high)/high.dot(high)*high
    assert high.dot(g) == 0
    print('individual, collective, projected:', list(u), list(v), list(g))
    directions.extend(g)
assert directions == [0,1,0]
step = dict(zip(params, (eta*g for g in directions)))
change = C.subs(step) - C.subs(origin)
assert change == cos(eta)-1 and trigsimp(change + 2*sin(eta/2)**2) == 0
assert diff(change,eta).subs(eta,0) == 0
assert diff(change,eta,2).subs(eta,0) == -1
assert change.subs(eta,pi/2) == -1 < 0
print('collective change:', change, 'at pi/2:', change.subs(eta,pi/2))
print('OK')
