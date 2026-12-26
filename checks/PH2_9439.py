from sympy import Matrix, Rational, diff, eye, factor, simplify, sqrt, symbols

print('Theorem 5.4 (25, 29, 31, 32); Theorem B.6 p. 14 (49, 51)')
w = Matrix(symbols('w1 w2'))
x = Matrix(symbols('x1 x2'))
a = symbols('a', real=True)
a0 = Rational(1, 4)
kappa = 1
v = Matrix([1, 1]) / sqrt(2)
assert kappa > 0 and v.dot(v) == 1
points = [eye(2).col(i) for i in range(2)]
weights = [Rational(1, 2)] * 2
assert sum(weights) == 1 and min(weights) > 0
L = (w.dot(x) - 1)**2 / 2
g = Matrix([diff(L, z) for z in x])
assert simplify(g - (w.dot(x) - 1)*w).is_zero_matrix
D = g.jacobian(w)
A = D*D.T


def mean(expr):
    u, z = [p*expr.subs(dict(zip(x, point))) for p, point in zip(weights, points)]
    return u + z


diag = dict.fromkeys(w, a)
P = kappa*mean(g.dot(g))/2
J = mean(L) + P
F = mean(g*g.T)
assert simplify(P - kappa*F.trace()/2) == 0
pen_flow = -Matrix([diff(P, z) for z in w])
assert simplify(Matrix([diff(F.trace(), z) for z in w]).dot(pen_flow)
                + 2*pen_flow.dot(pen_flow)/kappa) == 0
flow = -Matrix([diff(J, z) for z in w])
assert simplify(J.subs(diag) - (1-a)**2*(1+2*a**2)/2) == 0
assert simplify(D - w*x.T - (w.dot(x)-1)*eye(2)).is_zero_matrix
speed = (1-a)*(4*a**2-2*a+1)/2
assert simplify(flow.subs(diag) - Matrix([speed, speed])).is_zero_matrix
assert simplify(speed - (1-a)*((2*a-Rational(1, 2))**2+Rational(3, 4))/2) == 0
assert 0 < a0 < 1 and speed.subs(a, a0) > 0
E = v.dot(F*v)
e = factor(E.subs(diag))
assert simplify(e - 2*a**2*(1-a)**2) == 0
assert simplify(F.subs(diag) - e*v*v.T).is_zero_matrix
alpha = Rational(1, 5)
assert alpha > 0
for point in points:
    q = v.dot(A*v).subs(dict(zip(x, point))).subs(diag).expand()
    assert simplify(q - alpha - (5*a-2)**2/5) == 0
    print(point.T, 'v^T A v =', q, '>=', alpha)

initial = dict.fromkeys(w, a0)
e0 = E.subs(initial)
slope = Matrix([diff(E, z) for z in w]).dot(flow).subs(initial)
assert slope == (diff(e, a)*speed).subs(a, a0)
rate = -2*kappa*alpha
bound_slope = rate*e0
proof = (-2*kappa*mean(v.dot(g)*v.dot(A*g))).subs(initial)
assert e0 == Rational(9, 128) and slope == Rational(27, 256)
assert proof == -Rational(45, 1024) and proof != slope
assert bound_slope == -Rational(9, 320) and bound_slope < 0 < slope
print('a prime:', speed, 'E:', e)
print('E(0):', e0, 'E prime:', slope, 'rate:', rate, 'bound slope:', bound_slope)
print('(51) middle expression:', proof)

# Penalty-only flow at a single input.
v = points[0]
assert v.dot(v) == 1
initial = dict(zip(x, v)) | dict(zip(w, [Rational(1, 5), 1]))
penalty = kappa*g.dot(g)/2
velocity = -Matrix([diff(penalty, z) for z in w])
assert simplify(velocity + D.T*g).is_zero_matrix
assert simplify(D*velocity + A*g).is_zero_matrix
D0 = D.subs(initial)
A0 = A.subs(initial)
assert D0.is_lower and D0.diagonal() == Matrix([[-Rational(3, 5), -Rational(4, 5)]])
assert A0.is_positive_definite
single_F = g*g.T
F0 = single_F.subs(initial)
energy = v.dot(single_F*v)
e0 = energy.subs(initial)
slope = Matrix([diff(energy, z) for z in w]).dot(velocity).subs(initial)
assert e0 == Rational(16, 625)
assert slope == -v.dot((A0*F0 + F0*A0)*v) == Rational(2112, 15625) > 0
print('Penalty only (50): D =', D0, 'E(0):', e0, 'E prime:', slope)
print('OK')
