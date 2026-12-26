import sympy as s

R = s.Rational
p = [s.Matrix([-s.sqrt(3)/2, -R(1, 2)]), s.Matrix([s.sqrt(3)/2, -R(1, 2)]), s.Matrix([0, 1])]
w = s.symbols('w0:3', real=True)
t = s.Matrix(s.symbols('t0:2', real=True))
q = lambda v: (v.T*v)[0]
m = sum((w[i]*p[i] for i in range(3)), s.zeros(2, 1))
loss = sum(w[i]*q(p[i]-t) for i in range(3))
utility = sum(w[i]*(-q(p[0]-t)-q(p[1]-t)-q(p[i]-t)) for i in range(3))
sub = {w[2]: 1-w[0]-w[1]}
assert all(s.simplify(x.subs({t[0]:m[0], t[1]:m[1]}).subs(sub)) == 0 for x in s.derive_by_array(loss, list(t)))
U = s.simplify(utility.subs({t[0]:m[0], t[1]:m[1]}).subs(sub))
ws = {w[0]:R(1,3), w[1]:R(1,3), w[2]:R(1,3)}
wc = {w[0]:R(1,2), w[1]:R(1,2), w[2]:0}
Us, Uc = U.subs(ws), U.subs(wc)
B = s.simplify(Uc-Us)
assert s.simplify(U + 3 + q(m).subs(sub) + 2*m[1].subs(sub)) == 0
# The global maximum is attained at m=(0,-1/2), the bottom of the triangle.
assert s.simplify(U + 2 + m[0].subs(sub)**2 + (m[1].subs(sub)+1)**2) == 0
assert m.subs(ws) == s.zeros(2,1) and m.subs(wc) == s.Matrix([0,-R(1,2)])
assert all(q(pi)==1 for pi in p)
H = s.hessian(loss, t).subs(ws)
a = s.Matrix([s.diff(utility, x).subs(ws).subs({t[0]:0,t[1]:0}) for x in t])
b = s.Matrix([s.diff(loss, x).subs(wc).subs({t[0]:0,t[1]:0}) for x in t])
phi = (a.T*H.inv()*b)[0]
gamma = 2
# On the simplex tangent, compare the utility Hessian with the ambient norm.
T = s.Matrix([[1, 0], [0, 1], [-1, -1]])
curvature = -s.hessian(U, (w[0], w[1]))
assert curvature == 3*T.T*T
assert curvature - gamma*T.T*T == T.T*T
bound = phi**2/(2*gamma)
d = s.Matrix([wc[x]-ws[x] for x in w])
d2 = (d.T*d)[0]
alpha = s.symbols('alpha', real=True)
e = s.expand(U.subs({w[0]:ws[w[0]]+alpha*d[0], w[1]:ws[w[1]]+alpha*d[1]}))
assert H == 2*s.eye(2) and a == s.Matrix([0,-2]) and b == s.Matrix([0,1])
assert s.diff(e,alpha).subs(alpha,0) == -phi
assert -s.diff(e,alpha,2) == 3*d2 and 3 >= gamma
assert B > bound
c = s.symbols('c', positive=True)
eta = s.symbols('eta0:3', real=True)
weights = s.Matrix(eta)/c
for point in (ws, wc):
    assert weights.subs(dict(zip(eta, c*s.Matrix(w).subs(point)))) == s.Matrix(w).subs(point)
scaled_U = U.subs(dict(zip(w, weights)))
assert -s.hessian(scaled_U, eta[:2]) == curvature/c**2
scaled_bound = phi**2/(2*(gamma/c**2))
assert scaled_bound == c**2/4 and s.limit(scaled_bound, c, 0) == 0 < B
assert scaled_bound/q(c*d) == bound/d2 >= B
print('scaled bound =', scaled_bound)
# Corrected bound: gamma times the squared distance replaces gamma (gamma = 3 is the exact modulus).
mu = 3*d2
corrected = phi**2/(2*mu)
assert B <= -phi-mu/2 <= corrected
for name, value in [('U*',Us), ('U#',Uc), ('B',B), ('Phi',phi), ('a.b without the inverse Hessian',(a.T*b)[0]), ('gamma',gamma), ('bound',bound), ('gap',B-bound), ('distance squared',d2), ('e(alpha)',e), ('line curvature',-s.diff(e,alpha,2)), ('mu for gamma = 3',mu), ('corrected bound for gamma = 3',corrected)]:
    print(f'{name} = {value}')
print('OK')
