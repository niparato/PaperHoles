from sympy import (Matrix, Rational as Q, cos, diag, diff, expand, expand_trig,
                   eye, integrate, pi, simplify, sin, symbols, zeros)

a, t = symbols('a theta', real=True)
y, x = sin(t), cos(t)
gamma = Q(1, 2)
eta = Matrix([gamma, gamma])
phi = eye(2)
r = Matrix([s + cos(a)/3 for s in range(2)])
p = gamma + sin(a)/6
P = Matrix([1-p, p])
reset = gamma*P + (1-gamma)*eta
policy = (1 + gamma*cos(a-t))/(2*pi)
assert 0 < gamma < 1 and sum(eta) == 1 and min(eta) > 0
assert sum(P) == sum(reset) == 1 and gamma-Q(1, 6) > 0
assert all(phi.row(i).norm() == 1 for i in range(2))
rmax = max(abs(v.subs(cos(a), sign)) for v in r for sign in (-1, 1))


def avg(f):
    return expand(integrate(expand(expand_trig(f)), (a, -pi, pi)))


assert avg(policy) == 1 and avg(diff(policy, t)) == 0
# Amplitudes of the first two derivatives bound the score and its derivative.
floor = policy.subs(cos(a-t), -1)
L = diff(policy, t).coeff(sin(a-t))
assert floor > 0 and L > 0 and diff(policy, t, 2) == -L*cos(a-t)
B = L/floor
Ll = L/floor + B**2
assert B <= 1 and Ll <= 2
mu = P.applyfunc(lambda v: avg(policy*v))
M = Matrix([mu.T, mu.T])
assert (M*M).expand() == M and (mu.T*M).expand() == mu.T
m, rho = 1, gamma
assert max(1-v.subs(y, sign) for v in mu for sign in (-1, 1)) <= m
assert 0 < rho < 1
D = diag(*mu)
A = phi.T*D*(eye(2)-gamma*M)*phi
# For each row the off-diagonal is nonpositive; use the minimum row sum.
low = min(v.subs(y, sign) for v in mu for sign in (-1, 1))
assert low > 0 and A.expand() == A.T.expand() and simplify(A*Matrix([1, 1])-(1-gamma)*mu) == zeros(2, 1)
lam = (1-gamma)*low
radius = rmax/lam
R = r.applyfunc(lambda v: avg(policy*v))
b = phi.T*D*R
assert rmax > 0 and radius >= max(abs(v.subs(x, sign)) for v in R for sign in (-1, 1))/lam
V = (R + gamma/(1-gamma)*M*R).applyfunc(expand)
assert simplify(V-R-gamma*M*V) == zeros(2, 1)
assert simplify(A*V-b) == zeros(2, 1) and phi*V == V
assert sum((abs(v.subs({x: 0, y: 0})) + abs(v.coeff(x)) + abs(v.coeff(y)))**2 for v in V) < radius**2
j = diff(eta.dot(V), t)


def drift(kernel, s):
    td = r[s] + gamma*kernel.dot(V) - V[s]
    return avg(diff(policy, t)*td)


g = drift(reset, 0)
assert drift(reset, 1) == g
assert all(drift(P, s) == (1-gamma)*j for s in range(2))
F = integrate(g, t)
assert diff(F, t) == g and expand(diff(F, t, 2)) == -F
assert abs(F.coeff(x)) + abs(F.coeff(y)) < 1
print('Theorem 5.1; Assumptions 4.1-4.3; (14), (19), (22), (34), (47), (51) p. 30')
print('reward, density floor, B, Ll, L:', rmax, floor, B, Ll, L)
print('mu, lambda, radius:', mu, lam, radius)
print('V, J prime, g, F:', V, j, g, F)
print('actor mean with a P successor = (1-gamma) J prime:', drift(P, 0))
print('TD bound, drift perturbation factor:', rmax+(1+gamma)*radius, B*(1+gamma))
C = Matrix([[f.coeff(x), f.coeff(y)] for f in (j, g)])
inv = C.inv()
assert inv*Matrix([j, g]) == Matrix([x, y])
bound = 1/sum(v**2 for v in inv)
assert bound == Q(1, 12132) and bound > 0
slope = -g.coeff(x)/g.coeff(y)
point = {x: 1/(1+slope**2)**Q(1, 2), y: slope/(1+slope**2)**Q(1, 2)}
assert g.subs(point) == 0 and j.subs(point)**2 == Q(1, 2340)
print('inverse, lower bound, slope, squared gradient:', inv, bound, slope, j.subs(point)**2)
# Frozen policy at zero, at least two steps after conditioning.
nu = (1-gamma)*eta + gamma*mu
assert reset.applyfunc(lambda v: avg(policy*v)) == nu
assert nu.subs(t, 0) == eta
pair_tv = sum(abs(v) for v in (nu-eta).subs(t, 0))/2
assert simplify(p-reset[1]-sin(a)/12) == 0
# The Bernoulli TV is positive sin(a)/12 on (0, pi); use symmetry.
triple_tv = 2*integrate(policy.subs(t, 0)*(p-reset[1]), (a, 0, pi))
assert triple_tv == 1/(6*pi) and triple_tv > pair_tv
print('triple vs pair TV:', triple_tv, pair_tv)
print('OK')
