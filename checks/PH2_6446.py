from sympy import Matrix, symbols, eye, zeros, hessian, exp, expand, integrate, diff, sign, solve

x, y = symbols('x y', real=True)
t = symbols('t', positive=True)
z = Matrix([x, y])
h, g = y, (x - 2, -x - 2)
f = 0
sigma = alpha = eps = 1
assert sigma > 0 and alpha > 0 and eps > 0
assert h == y and g[0].diff(x) > 0 and g[1].diff(x) < 0
lo, hi = [-v.subs(x, 0) / v.diff(x) for v in reversed(g)]
assert lo < hi and lo == -hi
for v in (h, *g):
    assert hessian(v, z) == zeros(2)


def coefficients(point):
    active = [v for v in g if v.subs(x, point) >= 0]
    assert all(v.subs(x, point) <= 0 for v in g)
    J = Matrix([h] + [v + eps for v in active])
    A = J.jacobian(z)
    assert not A.free_symbols and A.rank() == A.rows
    G = A * A.T
    assert G == eye(A.rows)
    B = A.T * G.pinv()
    P = eye(2) - B * A
    H = -B * Matrix([(hessian(v, z) * P).trace() for v in J])
    assert H == zeros(2, 1)
    b = sigma**2 * (-P * Matrix([f]).jacobian(z).T / 2 - alpha * B * J + H / 2)
    assert A * b == -alpha * sigma**2 * J and A * P == zeros(A.rows, 2)  # property required in (1)
    return b.subs(y, 0), sigma * P


b, D = coefficients((lo + hi) / 2)
assert b == zeros(2, 1) and D == Matrix.diag(1, 0)
for end in (lo, hi):
    be, De = coefficients(end)
    assert De == zeros(2) and be.subs(x, end) == Matrix([-sign(end), 0])
    print('endpoint', end, 'drift', be[0].subs(x, end))


def integral(v):
    return integrate(v, (x, lo, hi))


rho = exp(-f) / integral(exp(-f))
assert rho > 0 and integral(rho) == 1
phi = x**4
Lphi = b[0]*diff(phi, x) + (D*D.T)[0, 0]*diff(phi, x, 2)/2
current = -sigma**2 * (rho*diff(f, x) + diff(rho, x))/2
lhs = integral(Lphi*rho)
rhs = integral(current*diff(phi, x))
stationary_change = integral(phi*rho) - integral(phi*rho)
assert Lphi == 6*x**2 and lhs == 6*integral(x**2*rho) == 8
assert lhs != rhs and lhs*t > stationary_change
assert all(diff(phi, x).subs(x, e) != 0 for e in (lo, hi))
# law kept by the printed equation: density c on the open segment, mass m at each endpoint
c, m, dhi, dlo = symbols('c m dhi dlo', real=True)  # dhi = phi'(2), dlo = phi'(-2), phi any C^2 function
inner = c * (dhi - dlo) / 2  # integral of c*phi''/2
ends = m * (coefficients(hi)[0][0].subs(x, hi) * dhi + coefficients(lo)[0][0].subs(x, lo) * dlo)
law = solve([(hi - lo) * c + 2 * m - 1, diff(inner + ends, dhi)], [c, m])
assert law[c] > 0 and law[m] > 0 and expand((inner + ends).subs(law)) == 0
print('Proposition 1 (pp. 3-4), Theorem B.2 (pp. 24-25)')
print('density', rho, 'second moment', integral(x**2*rho))
print('fourth moment change:', stationary_change, 'vs', f'{lhs}t')
print('proof:', lhs, 'vs', rhs)
print('law kept by the equation: density', law[c], 'and mass', law[m], 'at each endpoint')
print('mean drift under this law: interior', inner.subs(law), 'and endpoints', expand(ends.subs(law)))
print('OK')
