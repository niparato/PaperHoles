import sympy as s

x, u, z = s.symbols('x u z', real=True)
th, t = s.symbols('theta t', positive=True)


def normal(v):
    assert v.is_positive
    return s.exp(-x**2/(2*v))/s.sqrt(2*s.pi*v)


q0, p0 = 1, 1 + th
assert p0.is_positive
q, p = normal(q0+t), normal(p0+t)
for h in (q, p):
    assert h.is_positive and s.simplify(h.diff(t) - h.diff(x, 2)/2) == 0
q, p = q.subs(t, 1), p.subs(t, 1)
f = (u-1)**2/2
assert f.subs(u, 1) == 0 and f.diff(u, 2).is_positive and f.is_polynomial(u)
c1 = u**3*f.diff(u, 3)
c2 = 2*u**2*f.diff(u, 2) + 4*c1 + u**4*f.diff(u, 4)
assert c1 == 0 and c2 == 2*u**2
r = q/p
D = s.factor(p.diff(x)/p - q.diff(x)/q)
assert s.simplify(D - th*x/(2*(2+th))) == 0
weight = q**2/p
v = s.factor(-x/(weight.diff(x)/weight))
M = s.simplify(weight.subs(x, 0)/normal(v).subs(x, 0))
assert s.simplify(weight - M*normal(v)) == 0
assert s.simplify(v-(2+th)/(1+th)) == 0 and s.simplify(M-(2+th)/(2*s.sqrt(1+th))) == 0
assert s.simplify(2-v).is_positive  # uniform Gaussian tail


def mean(expr):
    # Integrate under p by removing r^2 and taking Gaussian moments.
    poly = s.Poly(s.simplify(expr/r**2), x)
    return s.factor(M*sum(a*s.factorial2(n-1)*v**(n//2)
                          for (n,), a in poly.terms() if n % 2 == 0))


J = mean(r**2*f.diff(u, 2)*D**2/2)
left = s.factor(J.diff(th))
# X = a Z + W. Gaussian regression uses Cov(X, X') / Var(X).
a = s.sqrt(p0)
V = a**2 + 1
assert s.simplify(p-normal(V)) == 0
velocity = s.simplify(a*a.diff(th)*x/V)
assert s.simplify(velocity-x/(2*(2+th))) == 0
stopped = c2.subs(u, r)*(-D)*D**2
right = mean(-stopped*velocity/2)
assert s.simplify(J-th**2/(16*(1+th)**s.Rational(3, 2))) == 0
assert s.simplify(right-3*th**3/(32*(2+th)*(1+th)**s.Rational(5, 2))) == 0
# (B.45) for quadratic f, differentiating at fixed x.
A = mean(p.diff(th)/p*r**2*D**2/2)
C = mean(r**2*f.diff(u, 2).subs(u, r).diff(th)*D**2/2)
score_term = mean(r**2*(D**2).diff(th)/2)
b45 = -A+C+score_term
b46 = mean(c1.subs(u, r)*(D**2).diff(th)/2)
b47 = mean(c2.subs(u, r)*D**3*velocity/2)
assert s.simplify(b45-left) == 0 and b46 == 0 and s.simplify(b47-right) == 0
L, R = left.subs(th, 1), right.subs(th, 1)
assert L == 5/(128*s.sqrt(2)) and R == 1/(128*s.sqrt(2)) and L > R
assert s.simplify(L/R) == 5
# D_f(q_T||p_T) = (E_p[r^2]-1)/2 with variances 1+T and 1+theta+T; M is its value at T = 1.
T = s.symbols('T', positive=True)
qT, pT = q0+T, p0+T
terminal = (pT/s.sqrt(qT*(2*pT-qT))-1)/2
assert s.simplify(terminal.subs(T, 1)-(M-1)/2) == 0
terminal_limit = s.limit(terminal, T, s.oo)
assert terminal_limit == 0
# Corrected surrogate: theta stays frozen in r, D and p, only the samples x_0 and X move.
# At t = 1, -d/dx log q_t(X|x_0) = X-x_0 = W =: w, and W does not depend on theta.
w = s.symbols('w', real=True)
score = s.simplify(p.diff(x)/p)
phi = r**2*f.diff(u, 2)
psi = phi + c1.subs(u, r)
# Z given X=x is N(a x/V, 1/V) and W = X-aZ.
EZ, EZ2 = a*x/V, 1/V + a**2*x**2/V**2
assert s.simplify(score + x-a*EZ) == 0  # (B.13): E[score(X) + W | X] = 0
cross = s.simplify(a.diff(th)*(x*EZ - a*EZ2))  # E[X' W | X=x]
first = -mean((psi*D**2).diff(x)*velocity)
inner = s.Poly(s.simplify((2*phi*D*(score+w)).diff(x)/r**2), w)
second = -mean(r**2*(inner.coeff_monomial(1)*velocity + inner.coeff_monomial(w)*cross))
# Product rule at fixed x, term by term.
assert s.simplify(first + mean(psi*D**2*p.diff(th)/p)) == 0
assert s.simplify(second - mean(phi*(D**2).diff(th))) == 0
corrected = s.factor((first+second)/2)
assert s.simplify(corrected-left) == 0
print('Theorem 3.2 (p. 6), (3.3), (3.4); Theorem 3.1')
print('D, M, v:', D, M, v)
print('J, derivative, surrogate:', J, left, right)
print('p. 26 (B.45), (B.46), (B.47):', b45, b46, b47)
for name, value in [('left', L), ('right', R), ('gap', L-R)]:
    num, den = s.fraction(s.simplify(value*s.sqrt(2)))
    print(f'{name} = {num}/({den} sqrt(2))')
print('left/right at theta = 1:', s.simplify(L/R))
print('(3.2) last term as T -> oo:', terminal_limit)
print('corrected surrogate, (B.13), (3.5), (3.6):', corrected, 'at theta = 1:', s.simplify(corrected.subs(th, 1)*s.sqrt(2)), '/ sqrt(2)')
print('OK')
