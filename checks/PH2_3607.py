from sympy import (Matrix, Rational as Q, atan, cos, diag, diff, eye, hessian,
                   pi, simplify, sin, sqrt, symbols, zeros)

print('Theorem 4.1 p. 6; C.10 p. 21; C.2 pp. 17-18; 3.1 pp. 4-5; 5.2 p. 7')
z = symbols('z1:6', real=True)
s = symbols('s', real=True)
a = [1, 1, 0, 0, 0]
b = [3, 1, -Q(1, 2), -Q(1, 2), -Q(1, 2)]
f = sum(u*sin(t) + v*(cos(t)-1) for t, u, v in zip(z, a, b))
c = Q(3, 4)
phi = s - c*(1-cos(s))
F = phi.subs(s, f)
x = dict.fromkeys(z, 0)
L1, L2 = 26, 150
eps, delta = Q(1, 100), Q(1, 20)
gx, gy, beta, lam = 1, Q(1, 2), Q(1, 4), Q(1, 2)
assert eps > 0 and delta > 0 and gy > 0 and lam > 0 and 0 < beta < pi/2
print('L1, L2, epsilon, delta:', L1, L2, eps, delta)

# Strict monotonicity makes every comparison bit identical, even for ties.
assert [diff(phi, s, k) for k in (1, 2, 3)] == [1-c*sin(s), -c*cos(s), c*sin(s)]
assert 1-c > 0
amps = [sqrt(u*u+v*v) for u, v in zip(a, b)]
G, D = 5, 4
assert sum(r*r for r in amps) < G**2 and max(amps) < D
B2 = (1+c)*D + c*G**2
B3 = (1+c)*D + c*(3*G*D + G**3)
assert max(D, B2) < L1 and max(D, B3) < L2
print('amplitudes:', amps, 'phi derivative range:', 1-c, 1+c, 'bounds:', B2, B3)

def derivatives(expr):
    assert expr.subs(x) == 0
    assert all(expr.subs(t, t+2*pi) == expr for t in z)
    return Matrix([diff(expr, t).subs(x) for t in z]), hessian(expr, z).subs(x)


g, H = derivatives(f)
g2, J = derivatives(F)
assert g == g2 == Matrix(a) and H == diag(*[-v for v in b])
assert J == H - c*g*g.T
assert g.norm() >= gx > eps
print('gradient:', g.T, 'norm:', g.norm(), 'curvature threshold:', sqrt(L2*eps))
print('leading block eigenvalues:', J[:2, :2].eigenvals())
y = eye(5)[:, 0]
assert y.norm() == 1
matrices, directions, ratios = [], [], []
for M, v in [(H, y), (J, Matrix([3, 1, 0, 0, 0])/sqrt(10))]:
    eig = M.eigenvals()
    low = min(eig)
    norm = max(map(abs, eig))
    assert M.is_symmetric and M.rank() == 5 and low < 0 < max(eig)
    assert (M*y).norm() == max(col.norm() for col in M.columnspace()) > 0
    assert norm > sqrt(L2*eps) and low < -sqrt(L2*eps)
    assert eig[low] == 1 and M*v == low*v and v.norm() == 1
    assert abs(y.dot(v)) >= gy and (M*v).norm() == norm >= lam
    # Positive dot product: tan(angle) = magnitude of determinant / dot product.
    assert g.dot(v) > 0 and v[2:] == g[2:] == [0, 0, 0]
    angle = atan(abs(g[0]*v[1]-g[1]*v[0])/g.dot(v))
    assert angle > beta
    matrices.append(M/norm)
    directions.append(M*y/(M*y).norm())
    ratios.append(norm/g.norm())
    print('spectrum:', eig, 'overlap:', y.dot(v), 'angle:', angle)
    print('target:', matrices[-1], 'direction:', directions[-1].T, 'ratio:', ratios[-1])

# Each coordinate difference lower bounds the relevant norm distance.
assert directions[0] == -y and directions[1]*sqrt(26) == Matrix([-5, -1, 0, 0, 0])
gaps = [abs(matrices[0][0, 1]-matrices[1][0, 1]),
        abs(directions[0][1]-directions[1][1]), abs(ratios[0]-ratios[1])]
assert gaps[0] == Q(3, 16) and simplify(gaps[1]*sqrt(26)) == 1
for gap in gaps:
    assert gap > 2*delta
    print('separation at least', gap, '>', 2*delta)
# Under one output law the two disjoint success events have total mass <= 1.
worst = Q(1, len(matrices))
assert worst < Q(2, 3)
print('smaller success probability at most', worst, '<', Q(2, 3))
print('OK')
