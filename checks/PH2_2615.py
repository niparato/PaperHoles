from sympy import Matrix, Rational, diff, limit, simplify, sqrt, symbols

print('Theorem 2 p. 39; Algorithm 1 p. 18; solution of (41) p. 48; equations 11, 12, 14, 26')
s = symbols('s', positive=True)
chi = sqrt(s)
log = 2*(chi-1)
assert chi.is_positive and diff(chi, s).is_positive
assert simplify(diff(log, s)*chi) == 1 and log.subs(s, 1) == 0
F = Matrix([[0,0],[0,1],[1,0],[1,1]])  # row and column indicators
print('indices', [(i+1)*10+j+1 for i,j in F.tolist()])
weights = Matrix([64,1,1,1])
T = weights/sum(weights)
assert min(T)>0 and sum(T)==1 and len(T)==4
rt = T.applyfunc(sqrt)
e = (rt/sum(rt)).applyfunc(simplify)
eta = F.T*e
assert eta == Matrix([Rational(2,11)]*2)
print('T', weights.T, '/',sum(weights), 'escort',e.T,'eta',eta.T)
w = weights.applyfunc(sqrt)
# Positive model: eliminate the interaction in log coordinates.
x,y,b,z = symbols('x y b z', positive=True)
r = Matrix([x,y,b,z])
interaction = Matrix([1,-1,-1,1])
assert interaction.dot(r.applyfunc(lambda a: log.subs(s,a*a))) == 2*(x-y-b+z)
v = Matrix([6,3,3,0])
assert simplify((v-w).dot(r).subs(b,x+z-y)-z)==0
assert v.dot(v)==54
print('Cauchy vector',v.T,'norm squared',v.dot(v))
t = symbols('t', positive=True)
u = Matrix([2,1+t,1+t,2*t])
p = u/u.norm()
assert all(a.is_positive for a in p) and simplify(p.dot(p))==1
assert simplify(interaction.dot(p))==0
sup = limit(w.dot(p),t,0,dir='+')
assert sup==v.norm() and limit(p[-1],t,0,dir='+')==0
print('supremum',sup,'infimum',2*(sqrt(sum(weights))-sup)/sum(w))
# Zero entries allowed with Log(0) = -2: the limit attains the infimum, but the gradient there is not zero.
r0 = v/v.norm()
assert log.subs(s,0)==-2 and r0.applyfunc(lambda a:a**2)==Matrix([4,1,1,0])/6
assert interaction.dot(r0)==0 and simplify(w.dot(r0)-sup)==0
g0 = (F.T*r0/sum(r0)).applyfunc(simplify)-eta
assert g0==Matrix([Rational(3,44)]*2)
# For theta=-c*(1,1) the roots 1+u/2 are (a, a-c/2, a-c/2, a-c). Nonnegative roots need a>=c, so the entries
# sum to at least 3*c**2/2. This is 1 at the limit, and a step along -g0 makes c larger: no normalizer is left.
c0 = 2*(r0[0]-r0[1])
assert r0[0]==c0 and simplify(3*c0**2/2)==1 and min(g0)>0
print('zero entries allowed: minimizer',(6*r0.applyfunc(lambda a:a**2)).T,'/ 6','gradient (26)',g0.T)


def clipped(a,c):
    raw = Matrix([a,c,c,2*c-a])
    active = raw.applyfunc(lambda h: max(0,h))
    n = active.norm()
    psi = 2*(1-a/n)
    theta = Matrix([2*(c-a)/n]*2)
    args = F*theta-psi*Matrix.ones(4,1)
    assert (args/2+Matrix.ones(4,1)).applyfunc(simplify)==raw/n
    roots = args.applyfunc(lambda h: max(0,1+h/2))
    P = roots.applyfunc(lambda h:h**2)
    assert min(P)==0 and sum(P)==1 and raw[-1]<0
    D = simplify(2*(1-rt.dot(roots))/sum(rt))
    assert simplify(D-2*e.dot(rt-roots))==0
    print('raw',raw.T,'/ sqrt',n**2,'P', (P*n**2).T,'/',n**2,
          'score numerator',w.dot(active),'D',D, f'{D:.5f}')
    return roots,D

A,DA = clipped(7,2)
B,DB = clipped(8,1)
assert DA>DB and w.dot(A)==60/sqrt(57) and w.dot(B)==sqrt(66)
print('gap',f'{DA-DB:.5f}')
dpsi = (F.T*A/sum(A)).applyfunc(simplify)
update = dpsi-eta
assert update==Matrix.zeros(2,1)
# Differentiate the normalized clipped roots at A on the fixed support.
J = Matrix(4,2,lambda i,j: (F[i,j]-dpsi[j])/2 if A[i]>0 else 0)
assert J.T*A==Matrix.zeros(2,1)
grad = -2*J.T*e
assert grad==Matrix([Rational(9,121)]*2) and grad!=update
print('claimed gradient',update.T,'actual',grad.T)
print('OK')
