from sympy import (Rational as Q, Matrix, Poly, diff, eye, hessian, integrate,
                   oo, simplify, symbols, zeros)

r = 4
omega = Q(1, r)
K = (2*r)**r
D, R = 4*r-Q(1, 16*r), 4*r+Q(1, 16*r)
delta = Q(1, 16*(K+1)**2)
assert r >= 4 and 0 < omega < 1 and R**2 == D**2+1
print('Theorem 4.2, Assumptions 2.1, 2.2, 2.3; A.9 pp. 22-23')
print('r, omega, K, D, R, delta:', r, omega, K, D, R, delta)
t = symbols('t', real=True)
B = t*(1-t**2)**3
jets = [diff(B, t, j) for j in range(3)]
for end in (-1, 1):
    assert all(p.subs(t, end) == 0 for p in jets)
value, slope = [p.subs(t, 0) for p in jets[:2]]
assert value == 0 and slope == 1
bounds = [sum(map(abs, Poly(p, t).all_coeffs())) for p in jets[1:]]
Cpsi, Lxx = D*bounds[0]+1, D*bounds[1]/delta
print('derivative bounds, Cpsi, Lxx:', bounds, Cpsi, Lxx)
# Compare the exact r-th powers of all adjacent spacings with (4 delta)^r.
scale = D/(2*R)
assert scale > Q(1, 4) and D > 0 and delta > 0
for k in range(K):
    b_power = Q(1, (k+2)**(r+1))
    assert b_power >= Q(1, (K+1)**(2*r))
    assert scale**r*b_power > (4*delta)**r
# Disjoint supports: on each use t=(u-a)/delta; outside use zero.
u, v, a = symbols('u v a', real=True)
x = (u, v)
y, w = symbols('y1 y2'), symbols('w1 w2')
phi = -sum(z*z for z in y)/2
mixed = Q(1, 4)
mu, theta = 1, Q(1, 2)
assert 0 < theta < 1 and 2*theta == 1 and mu > 0
for h in (D*delta*B.subs(t, (u-a)/delta), 0):
    psi = v+h-sum(z*z for z in w)/2
    for F, inner in ((phi, y), (psi, w)):
        H = hessian(F, inner)
        assert H == -eye(2)
        eta = smooth = -H[0, 0]
        grad = Matrix([diff(F, z) for z in inner])
        assert Matrix(inner)+grad == zeros(2, 1)
        assert grad.jacobian(x) == zeros(2) and mixed > 0
    assert hessian(phi, x) == zeros(2) and all(diff(phi, z) == 0 for z in x)
    assert phi.subs(dict.fromkeys(y, 0)) == 0
    g = psi.subs(dict.fromkeys(w, 0))
    gx = Matrix([diff(g, z) for z in x])
    # Equation (6): after factoring out the positive part, use the v component.
    assert mu*abs(diff(psi, v)) >= 1
    for j, bound in enumerate((Cpsi-1, Lxx), 1):
        polynomial = diff(g, u, j).subs(u, a+delta*t)
        assert sum(map(abs, Poly(polynomial, t).all_coeffs())) <= bound
    assert g.subs({a: 0, u: 0, v: -1}) <= 0
    assert g.subs(u, a) == v
    if h:
        first = gx.subs(u, a)
    else:
        last = gx

Lf = smooth+mixed**2/eta
Cg = v0 = Q(1, 2)
cap = 1/(Lf+mixed)
assert 0 < mu*Cg**(2-2*theta) < min(1, cap)
T, b = symbols('T b', positive=True)
gamma = mu*Cg**(2-2*theta)/T**Q(1, 3)
alpha = T**Q(1, 3)*b
assert simplify(gamma*alpha) == b/2
factor = Q(1, 2)
assert 0 < factor < 1 and 4*theta-2 == 0
print('Lf, mixed, cap, gamma:', Lf, mixed, cap, gamma)
print('inner log coefficients:', 2/(1-factor), max(1, 1/(2*theta))/(1-factor))
for grad, norm, du in [(first, R, -scale*b), (last, 1, 0)]:
    rho = grad.norm()
    assert rho == norm and rho > 0
    multiplier = alpha*rho/grad.dot(grad)  # (8), positive residual and zero objective gradient
    assert multiplier.is_positive
    move = (-gamma*multiplier*grad).applyfunc(simplify)
    assert move[0] == du and move[1] == -b/(2*norm)
    print('gradient and displacement:', list(grad), list(move))

s = symbols('s', positive=True)
weight = s**(-1-omega)
assert diff(weight, s).is_negative
full, tail = [integrate(weight, (s, n, oo)) for n in (1, K+1)]
assert full == r and simplify(tail**r) == Q(r**r, K+1)
tail_cap = Q(1, 2)
assert tail**r < tail_cap**r
loss = full/(2*R)+tail_cap/2
epsilon = Q(1, 8)
assert 0 < loss < Q(3, 8) and v0-loss > epsilon and v0 <= Cg
print('integrals:', full, tail, 'tail below', tail_cap)
print('loss below', loss, '< 3/8; residual above', v0-loss, '>', epsilon)
print('excess above tolerance exceeds', v0-loss-epsilon)
product_bound = simplify(gamma*alpha/b*full)
assert product_bound > 0 and 1/product_bound == Q(2, r)
assert 2*theta == 1 and 6*theta == 3
print('A_T gamma below', product_bound, 'reciprocal above', 1/product_bound)
print('OK')
