from sympy import Matrix, Rational as Q, diff, expand, integrate, simplify, symbols

a, b, t, mu = symbols('a b t mu', real=True)
x = Matrix([a, b])
h = b - t*a
# Each squared hinge has gradient h_+ times the normal.
n = Matrix([diff(h, z) for z in x])
bound = integrate(n.dot(n), (t, 0, 1))
Ltheta = 2
d = 1 - Q(2, Ltheta)
assert bound == Q(4, 3) <= Ltheta and d == 0
# Cocoercivity gives this coefficient on the squared gradient difference.
assert 1 - 2/bound <= d < 1
ends = [h.subs(t, i) for i in (0, 1)]
assert ends == [b, b-a]
A = Matrix([[0, 1]])
yobs = sigma = 1
f = ((A*x)[0]-yobs)**2/(2*sigma**2)
grad = Matrix([diff(f, z) for z in x])
H = grad.jacobian(x)
assert H.is_positive_semidefinite and H.norm(2) == 1
# On b <= 0 the gap is positive unless b = 0.
u = symbols('u', positive=True)
assert expand(f.subs(b, -u)-f.subs(b, 0)).is_positive
assert ends[1].subs(b, 0) == -a
start = {a: 1, b: 0}
assert max(e.subs(start) for e in ends) == 0 and f.subs(start) == f.subs(b, 0)
w, c, alpha = Q(1, 4), 1, Q(2, 3)
assert 0 < w < Q(2, Ltheta) and w < (1-d)/2
assert 0 < alpha < 1 < 2*alpha and c > 0
mu1 = c*2**(-alpha)
assert 0 < mu1 < 1
# On the invariant strip the positive part ends at b/a.
root = b/a
assert simplify(h.subs(t, root)) == 0
phi = integrate(h**2/2, (t, 0, root))
assert phi == b**3/(6*a)
T = x - Matrix([diff(phi, z) for z in x])
y = (1-w)*x + w*T
an, bn = xnext = y - mu*grad.subs(dict(zip(x, y)), simultaneous=True)
assert simplify(an-a-b**3/(24*a**2)) == 0
v = y[1]
assert v == b-b**2/(8*a) and simplify(bn-(1-mu)*v-mu) == 0
# a=1+r, b=1/(1+q) covers the strip except b=0.
r, q = symbols('r q', nonnegative=True)
strip = {a: 1+r, b: 1/(1+q)}
assert v.subs(b, 0) == (an-a).subs(b, 0) == 0
for expr in (an-a, b-v, diff(v, b), v-v.subs(a, 1)):
    num, den = expr.subs(strip).as_numer_denom()
    assert expand(num).is_nonnegative and den.is_positive
b1 = bn.subs(start).subs(mu, mu1)
assert b1 == mu1 and b1 >= mu1**Q(1, 2)/2
# At s=sqrt(mu)/2, normalize the excess by mu and use s<=1/2.
s = symbols('s', positive=True)
excess = simplify((bn.subs({a: 1, b: s, mu: 4*s**2})-s)/(4*s**2))
margin = (excess - s**2/8).subs(s, Q(1, 2))
assert simplify(excess-margin-(Q(1, 2)-s)-s**2/8) == 0 and margin == Q(15, 32) > 0
inc = an-a
linear = simplify(3*a**2*inc)
assert linear == b**3/8
assert simplify(an**3-a**3-linear-3*a*inc**2-inc**3) == 0
power = alpha*Q(3, 2)
coef = linear.subs(b, Q(1, 2))*c**Q(3, 2)
assert coef == Q(1, 64) > 0 and power == 1  # divergent harmonic lower bound
print('Theorem 4.5, Algorithm 1, Theorem 4.6; Appendix D p. 24')
print('gradient bound', bound, 'd', d, 'w', w, 'alpha', alpha)
print('Phi', phi, 'next', xnext, 'margin', margin)
print('cube increment >=', linear, '>=', coef, '/ (k+1)^', power)
# Proposition 4.1: squared positive part, inputs b and -b, zero biases.
assert (u**2).diff(u).is_positive and (u**2).diff(u, 2).is_positive
assert (u**2).subs(u, 0) == (u**2).diff(u).subs(u, 0) == 0
weights = [Q(1, 2), Q(1, 2)]
assert min(weights) >= 0
psi = weights[0]*b**2
assert psi == weights[1]*(-b)**2 == b**2/2
G = Matrix([diff(psi, z) for z in x])
T2 = x-G
assert G.jacobian(x).norm(2) <= Ltheta and T2 == Matrix([a, 0])
assert T2.jacobian(x).norm(2) == 1
# At b=0 the hinge is inactive for a>=0 and active for a<0.
assert h.subs({a: r, b: 0, t: q}).is_nonpositive
assert integrate(h.subs({a: -u, b: 0})**2/2, (t, 0, 1)).is_positive
L2 = H.norm(2)+bound
assert L2 == Q(7, 3)
c2 = alpha2 = Q(1, 4)
assert c2 > 0 and 0 < alpha2 < 2*alpha2 < 1
Y = (1-w)*x+w*T2
V = Y[1]
assert Y == Matrix([a, 3*b/4])
g2 = Matrix([diff(f+phi, z) for z in x])
A2, B2 = Y-mu*g2.subs(b, V)
bracket = 1-mu*(1+V/(2*a))
assert simplify(A2-a-mu*V**3/(6*a**2)) == 0
assert simplify(B2-mu-V*bracket) == 0
assert 1-c2*(1+V.subs(b, 1)/2) > 0
assert simplify(1-mu-bracket-mu*V/(2*a)) == 0
linear2 = simplify(3*a**2*(A2-a))
assert linear2 == mu*V**3/2
# b >= mu_previous >= mu for k >= 2.
coef2 = simplify(linear2.subs(b, mu)/mu**4)
assert coef2 == Q(27, 128) and 4*alpha2 == 1
print('Proposition 4.1 p. 6, T', T2, 'gradient bound', L2, 'steps', c2, alpha2)
print('next', A2, B2, 'cube coefficient', coef2)
print('OK')
