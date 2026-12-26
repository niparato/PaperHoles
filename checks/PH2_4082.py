from sympy import Matrix, Rational as Q, eye, zeros, symbols, sqrt, diff, simplify, exp, pi

A = 10**9
t, R, E, r = Q(1, A), Q(1, 100), Q(1, 10**6), Q(1, 1000)
d = 10**11
print('A=10^9 R=0.01 E=10^-6 r=10^-3 d=10^11')
u = symbols('u')
f = 1-10*u**3+15*u**4-6*u**5
print(f)
assert [f.subs(u, i) for i in (0, 1)] == [1, 0]
assert simplify(diff(f,u) + 30*u**2*(1-u)**2) == 0
assert simplify(diff(f,u,2) + 60*u*(1-u)*(1-2*u)) == 0
# u(1-u) <= 1/4, |1-2u| <= 1. Both derivatives vanish at the joins.
s = Q(4,3)
c1, c2 = 30*s/16, 27
assert 60*s**2/4 <= c2
D, H = 2*c1, 4*c2+2*c1
print('psi', float(c1), c2, 'cutoff', D,H)
lo, hi = Q(97,100), Q(103,100)
assert lo <= (1-R)**2 <= (1+R)**2 <= hi
assert 2*sqrt(2)*R <= hi-1 == 1-lo
assert 2*(1+R) <= 3 and 2*sqrt(2) <= 3
assert lo**-2 <= 2 and 2*3/lo**3 <= 7 and 6*3**2/lo**4 <= 62
assert 2*lo/hi**2-hi > Q(4,5)**2
assert 2*(3*2+hi*7)+3 <= 30
assert 2*(2*2+2*3*7+hi*62)+2 <= 222
vmin = Q(4,5)
assert 30/(2*vmin) <= 20 and 222/(2*vmin)+900/(4*vmin**3) <= 1000
print('range 0.97 1.03 inverse square 2 7 62 radicand >0.64 derivatives 30 222; v 20 1000')
P = 20*R
P1 = 20+D*P/R
assert 1000+2*D*20/R+H*P/R**2 <= 300000
G1, G2 = 1+D, 2*D+H
print('phi',float(P),P1,300000,'g derivatives',G1,G2,'/E')
a, c, m = E*300000, P*G2/E, P1*G1
mu = Q(1,2)
margin = (1-a-mu)*(A-c-mu)-m**2
assert 1-a > mu and margin > 0
assert 2*A-1-a > 0 and (2*A-1-a)*(A-c) > m**2
print('lower blocks',float(1-a), A-c, m, 'mu',float(mu),'margin',float(margin))
assert R**2+E**2 < 9 and A >= 1 and 9 > 3*sqrt(2)
assert 0 < d
x,y,z = symbols('x y z', real=True)
p = Matrix([x,y])
J = Matrix([[0,-1],[1,0]])
w = sqrt((1+t**2)/2)
h = zeros(3,1)
for b in map(Matrix, [(1,0),(-1,0),(0,1),(0,-1)]):
    T = (p+b).dot(p+b)
    n = (T+t**2)/(1+t**2)
    U = 1+2*b.dot((J-eye(2))*p)
    v = sqrt(2*n/U**2-T)
    assert v.subs({x:0,y:0}) == 1
    for sign in (-1,1):
        base = p.dot(p)/2+b.dot(p)+A*z**2/2+sign*z
        star = (-b).col_join(Matrix([-sign*t]))
        assert R**2 < b.dot(b) and star.dot(star) < 9
        assert all(diff(base,q).subs(dict(zip((x,y,z),star))) == 0 for q in (x,y,z))
        cost = base+sign*z*(v-1)
        assert cost.subs({x:0,y:0,z:0}) == 0
        grad = Matrix([diff(cost,q).subs(z,0) for q in (x,y,z)])
        assert grad == (p+b).col_join(Matrix([sign*v]))
        delta = Matrix([x,y,0])-star
        # Both weights are positive by the bounds on U and the radicand.
        assert simplify(delta.dot(delta)-(w*U)**2*grad.dot(grad)) == 0
        h += w*U*grad
h = h.applyfunc(simplify)
assert h == (8*w*J*p).col_join(Matrix([0]))
B = h[:2,:].jacobian(p)
assert B+B.T == zeros(2)
assert simplify(p.dot(-h[:2,:])) == 0
V = h.dot(h)
assert simplify(V-64*w**2*p.dot(p)) == 0 and 64*w**2*r**2 > 0
print('p. 22 symmetric block',B+B.T,'V=64 w^2 r^2 > 0; Vdot=0')
k = symbols('k', integer=True, nonnegative=True)
alpha = 1/(8*w*(k+1))
assert alpha.is_positive
q = p-alpha*h[:2,:]
assert simplify(q.dot(q)-(1+1/(k+1)**2)*p.dot(p)) == 0
# Harmonic steps; sum of reciprocal squares = pi^2/6.
assert 0 < r < r*exp(pi**2/12) < Q(2277,10**6) < R/2
print('radius <= r exp(pi^2/12) < 0.002277; lower bound',r)
print('OK')
