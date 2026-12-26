from sympy import Matrix, Rational as R, eye, zeros, ones, symbols, diff, factor, expand, Poly, sqrt, solve, I, QQ, exp, prod
from sympy.polys.matrices import DomainMatrix

s, t, z, x, a, lam = symbols('s t z x a lam', real=True)
mu = gamma = eta = rho = R(1, 2)
alpha = zeta = R(1, 20)
f = x**2/2
L = diff(f, x, 2)
assert L > 0 and diff(f, x).subs(x, 0) == 0 and 0 < mu*L < 1
assert 0 < gamma < 1 and min(alpha, eta, rho) > 0 and rho < 2*(1-L*mu)
W = Matrix([[3,9,-12],[-13,5,8],[10,-14,4]])/28
Q = Matrix([[-18,42,-24],[-4,8,-4],[22,-50,28]])/100
for M, den in [(W,28),(Q,100)]:
    print(den*M, '/', den)
    assert all(M) and M*ones(3,1) == M.T*ones(3,1) == zeros(3,1)
    assert max(sum(abs(v) for v in M.row(i)) for i in range(3)) == 1
    assert any(M[i,j] > 0 for i in range(3) for j in range(3) if i != j)
for u in range(3):
    for v in range(3):
        k = symbols('k', integer=True, nonnegative=True)
        messages = {k}
        assert len(messages) == 1 and abs(k-next(iter(messages))) == 0
spec = sorted(Q.eigenvals())
assert spec == [0,R(3,50),R(3,25)]
assert Q.norm()**2 < 1 and eta*Q.norm() < 2
S = eta*rho*(W+W.T)
assert min(e for e in S.eigenvals() if e != 0) == (6-sqrt(3))/56 > zeta
assert (S-zeta*(eye(3)-ones(3)/3)).is_positive_semidefinite
print('alpha and zeta', alpha, 'Q', spec, 'F squared', Q.norm()**2, 'symmetric spectrum', S.eigenvals(), '(6 +/- sqrt(3))/56')
P = z**2+(eta*lam-1+a-gamma)*z+gamma*(1-a)+eta*lam*(a-gamma)
# Bilinear extrema on the rectangle occur at its corners.
for b in (0,alpha):
    for l in (0,max(spec)):
        p = P.subs({a:b,lam:l})
        assert p.subs(z,0)>0 and p.subs(z,R(3,4))<0 and p.subs(z,1)>=0
assert expand(P.subs(z,1)-a*(1-gamma)-eta*lam*(1+a-gamma)) == 0
X = Matrix([1,-1,0])
X1 = ((1-mu)*eye(3)-s*W)*X
C0 = expand(X.dot(X)+X1.dot(X1))
assert C0 == R(5,2)-3*s/7+117*s**2/98
print('C0 (63)', C0)
B = Matrix([[1,0],[0,1],[-1,-1]])
w,q = [(M*B)[:2,:] for M in (W,Q)]
assert B*w == W*B and B*q == Q*B
E,O = eye(2),zeros(2)
# Stack X,G,P,H; use (31) after substituting the unprojected step.
rowX = ((1-mu)*E-s*w).row_join(mu*E).row_join(O).row_join(O)
rowG = E.row_join(O).row_join(O).row_join(O)-rowX-(s*w).row_join(O).row_join(O).row_join(O)
rowG = rho/mu*rowG + O.row_join((1-alpha)*E).row_join(O).row_join(alpha*E)
M = Matrix.vstack(rowX,rowG,O.row_join(eta*(gamma-1)*E).row_join(E-eta*s*q).row_join(O),O.row_join(O).row_join(-s*q).row_join(gamma*E))
assert rowG == rho*E.row_join(O).row_join(O).row_join(O)+O.row_join((1-rho-alpha)*E).row_join(O).row_join(alpha*E)
Ma = M.copy()
Ma[2:4,2:4] = (1-rho-a)*E
Ma[2:4,6:8] = a*E
char_a = (z*eye(8)-Ma).det(method='domain-ge')
char = char_a.subs(a,alpha)
fast = Matrix([[1-mu,mu],[rho,1-rho-alpha]])
assert all(abs(e)<1 for e in fast.eigenvals()) and gamma<1
assert expand(char.subs(s,0)-((z-1)*(z-gamma)*(z*E-fast).det())**2)==0
print('at zero',factor(char.subs(s,0)))
D = Poly(char_a.subs(z,1+s**2*t),s)
assert all(D.nth(i)==0 for i in range(4))
h = 2450*t**2-11655*t+891
assert expand(D.nth(4)-h.subs(t,20*a*t)/15680000) == 0
print('leading determinant',factor(D.nth(4).subs(a,alpha)))
roots = sorted(solve(h,t))
assert len(roots)==2 and roots[1]>roots[0]>0
Y = X[:2,:].col_join(zeros(6,1))
# Also check the first step using only diagonal initial memories.
Y1 = M*Y
first = ((1-mu)*eye(3)-s*Matrix.diag(*W.diagonal()))*X
Y1[:2,0] = (first-ones(3,1)*sum(first)/3)[:2,:]
for initial in (Y,Y1):
    A = z*eye(8)-Ma
    A[:,0] = initial
    N = Poly(A.det(method='domain-ge').subs(z,1+s**2*t),s)
    assert all(N.nth(i)==0 for i in range(3))
    print('leading numerator',factor(N.nth(3).subs(a,alpha)))
    assert expand(N.nth(3)+3*(350*20*a*t-27)/1120000) == 0
    assert all(N.nth(3).subs(t,r/(20*a)).simplify() != 0 for r in roots)
print('nonzero residues at both growing modes',roots)
# (145) relative to (156) on the unit circle: scale both by s.
u = (1+I*s**2)/(1-I*s**2)
delta = u-1
reduced = rho*(delta*E+eta*s*w)/(u*delta)
mid = (delta+alpha)*E+eta*(1+alpha/(u-gamma))*s*q
assert mid.subs(s,0) == alpha*E and mid.subs(s,0).det()!=0
limit156 = (s*reduced).applyfunc(lambda v: v.cancel().subs(s,0))
limit145 = (delta*E+eta*s*q).subs(s,0)*mid.subs(s,0).inv()*limit156
assert limit145 == O and limit156 == rho*eta*w/(2*I) != O
print('pp. 14, 31, 32; (31), (35), (36), (145), (156)',limit145,limit156)
# Repair, 1: two graph Laplacians on the directed 5-cycle with loops, same parameters.
def step(w, q, al):  # one update of X,G,P,H
    E,O = eye(w.rows),zeros(w.rows)
    return Matrix.vstack(Matrix.hstack((1-mu)*E-s*w,mu*E,O,O),Matrix.hstack(rho*E,(1-rho-al)*E,O,al*E),
                         Matrix.hstack(O,eta*(gamma-1)*E,E-eta*s*q,O),Matrix.hstack(O,O,-s*q,gamma*E))
assert step(w,q,alpha) == M
weights = (12,1,8,6,1)
C = Matrix(5,5,lambda i,j: 1 if (i-j) % 5 == 1 else 0)
W5,Q5 = (eye(5)-C)/2,(eye(5)-C)*Matrix.diag(*weights)/14
for M5 in (W5,Q5):  # pattern of the graph, nonpositive off-diagonals, induced infinity norm one
    assert all((M5[i,j] != 0) == ((i-j) % 5 in (0,1)) and (i == j or M5[i,j] <= 0) for i in range(5) for j in range(5))
    assert max(sum(abs(v) for v in M5.row(i)) for i in range(5)) == 1
assert W5*ones(5,1) == W5.T*ones(5,1) == Q5.T*ones(5,1) == zeros(5,1)
spec5 = [R(0),R(4),R(9),(15-sqrt(73))/2,(15+sqrt(73))/2]  # eigenvalues of 14 Q5
assert expand((x*eye(5)-14*Q5).det()-prod([x-e for e in spec5])) == 0 and all(e >= 0 for e in spec5)
for e in spec5:  # Assumption 1: distinct roots, both inside the unit circle (|b|<1, |c|<1+b for z^2+cz+b)
    c,b = [Poly(P.subs({a:alpha,lam:e/14}),z).nth(i) for i in (1,0)]
    assert expand(c**2-4*b) != 0 and abs(b) < 1 and abs(c) < 1+b
assert eta**2*max(sum(abs(v) for v in Q5.col(i)) for i in range(5)) < 4  # |Q|_2^2 <= |Q|_1 |Q|_inf
assert (eta*rho*(W5+W5.T)-zeta*(eye(5)-ones(5)/5)).is_positive_semidefinite
B5 = eye(4).col_join(-ones(1,4))
w5,q5 = [(M5*B5)[:4,:] for M5 in (W5,Q5)]
assert B5*w5 == W5*B5 and B5*q5 == Q5*B5
quartic = expand((x*eye(4)+28*w5*q5).det())
assert quartic == x**4+28*x**3+269*x**2-482*x+6840
factor10 = eta*rho/(alpha*mu)
assert factor10 == 10
dm = DomainMatrix.from_Matrix((1+s**2*t)*eye(16)-step(w5,q5,alpha)).convert_to(QQ[s,t])
D5 = Poly(dm.domain.to_sympy(dm.charpoly()[-1]),s)  # det of a 16 x 16 matrix
assert all(D5.nth(i) == 0 for i in range(8))
lead5 = Poly(D5.nth(8),t)
assert (lead5.monic()-Poly((t*eye(4)+factor10*w5*q5).det(),t)).is_zero
assert expand(h/2450-(t*eye(2)+factor10*w*q).det()) == 0  # the same formula in the first example
growing = [r for r in Poly(quartic,x).nroots() if r.as_real_imag()[0] > 1]
assert len(growing) == 2
print('5-cycle weights',weights,'/ 14, eigenvalues of 14 Q',spec5)
print('leading determinant ~ det(t I +',factor10,'W Q), det(x I + 28 W Q) =',quartic,', roots with positive real part',growing)
# Repair, 2: Q^T Q is positive semidefinite, so W = Q^T has no growing slow mode.
assert (Q.T*Q).is_positive_semidefinite and (Q5.T*Q5).is_positive_semidefinite
# Repair, 3: first example, any alpha >= iota: D < 0 at z = 1+iota^2/(25 alpha) for 0 < iota <= 1/5, hence a real eigenvalue above one.
v = symbols('v',positive=True)  # v = iota/alpha in (0,1]
g = Poly(expand(char_a.subs({a:s/v,z:1+s*v/25})/s**4),s,v)
g0 = Poly(g.as_expr().subs(s,0),v)
assert all(c > 0 for c in g0.all_coeffs()[:-1]) and g0.eval(1) < 0
assert sum(abs(c)*R(1,5)**m[0] for m,c in g.terms() if m[0] > 0) < -g0.eval(1)
print('D < 0 at z = 1+iota^2/(25 alpha) for every iota <= min(alpha,1/5): leading term',factor(g0.as_expr()))
# Start X0 = (1,1,1): W and Q drop out. With Y = X+G: Y' = (1-a)Y+aX >= (1-a)Y and X' = Y/2, so X_k >= (1-a)^k/2.
u1 = ones(3,1)
assert W*u1 == Q*u1 == zeros(3,1)
g1,x1 = symbols('g1 x1')
nx,ng = (1-mu)*x1+mu*g1,rho*x1+(1-rho-a)*g1
assert expand(nx+ng-(1-a)*(x1+g1)-a*x1) == 0 and expand(nx-(x1+g1)/2) == 0
low = (1-exp(-1))/(2*R(21,20))  # average over K = ceil(1/alpha), alpha <= 1/20: alpha K <= 21/20, (1-alpha)^K <= 1/e
assert 3*low**2/2 > R(1,8)
C0one = 3*(1+(1-mu)**2)
assert C0one/mu == R(15,2)
for al in (R(1,20),R(1,100),R(1,400)):
    K = int(1/al); X_,G_,total = R(1),R(0),R(0)
    for k in range(K): total += X_; X_,G_ = (X_+G_)/2,X_/2+(R(1,2)-al)*G_
    gap = 3*(total/K)**2/2
    assert gap > R(1,8) and C0one/(mu*K) <= 15*al/2
    print('alpha',al,'K',K,'gap in (14)',float(gap),'> 1/8, C0/(mu K) =',C0one/(mu*K),'= 15 alpha/2')
print('(13): divergent versus zero limit')
print('OK')
