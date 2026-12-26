import sympy as s

A = s.Matrix([[1, 0], [0, 1]])
B = s.Matrix([[1, 1], [0, 3]])
def conv(a, b):
    return s.Matrix(3, 3, lambda i, j: sum(a[k, l]*b[i-k, j-l] for k in range(2) for l in range(2) if 0 <= i-k < 2 and 0 <= j-l < 2))
def vec(m):
    return s.Matrix(list(m))
def C(a):
    return s.Matrix.hstack(*(vec(conv(a, s.Matrix(2, 2, lambda i, j: int(2*i+j == k)))) for k in range(4)))
v = conv(A, B)
assert v == s.Matrix([[1,1,0],[0,4,1],[0,0,3]])
na, nb = sum(x*x for x in A), sum(x*x for x in B)
assert (na, nb, nb-na) == (2,11,9)
for a, b in [(A,B),(-A,-B),(s.sqrt(s.Rational(2,11))*B,s.sqrt(s.Rational(11,2))*A),(-s.sqrt(s.Rational(2,11))*B,-s.sqrt(s.Rational(11,2))*A)]:
    assert conv(a,b) == v
    assert s.simplify(sum(e**2 for e in b)-sum(e**2 for e in a)) == 9
assert na-nb == -9
J = C(B).row_join(C(A))
J2 = (s.sqrt(s.Rational(11,2))*C(A)).row_join(s.sqrt(s.Rational(2,11))*C(B))
assert J.rank() == J2.rank() == 7
assert J.row_join(J2).rank() == 7
K, K2 = J*J.T, J2*J2.T
q = vec(v)
r1, r2 = (q.T*K*q)[0], (q.T*K2*q)[0]
assert (r1, r2, r2-r1) == (502, s.Rational(5567,11), s.Rational(45,11))
# Scaling direction yields the output itself, so it is tangent.
assert J * s.Matrix.vstack(vec(A), s.zeros(4,1)) == q
x, y = s.symbols('x y')
pa, pb = 1+x*y, 1+y+3*x*y
assert s.factor(pa*pb) == pa*pb
assert s.factor_list(pa)[1] == [(pa,1)]
assert s.factor_list(pb)[1] == [(pb,1)]
z = s.symbols('z', real=True)
assert s.factor(2*z*z+9*z-11) == (z-1)*(2*z+11)
assert s.expand((z-s.Rational(2,11))*(11*z+11)) == 11*z*z+9*z-2
# Local equations for the image, via rank-two symmetric lift.
u = s.symbols('u0:9'); t = s.symbols('t')
S = s.Matrix([[2*u[0],u[1],u[3],t],[u[1],2*u[2],u[4]-t,u[5]],[u[3],u[4]-t,2*u[6],u[7]],[t,u[5],u[7],2*u[8]]])
def minor(rows, cols): return S.extract(rows,cols).det().expand()
d1 = minor([0,1,2],[0,1,2]); d2 = minor([0,1,2],[0,1,3])
f = s.expand(u[0]*minor([0,1,3],[0,1,3])-u[2]*d1)
assert s.degree(f,t) == 1
alpha, beta = f.coeff(t), f.subs(t,0)
sub = dict(zip(u,list(v)))
print('F(v,t) =', f.subs(sub), '; alpha =', alpha.subs(sub))
T = -beta/alpha
assert alpha.subs(sub) != 0
G = [d1.subs(t,T), d2.subs(t,T)]
D = s.Matrix([[s.diff(g, u[i]).subs(sub) for i in range(9)] for g in G])
print('local equation Jacobian rank =', D.rank())
assert D.rank() == 2
# The symmetric lift of a product is ab^T+ba^T, proving its minors vanish.
aa = s.symbols('a0:4'); bb = s.symbols('b0:4')
prod = conv(s.Matrix(2,2,aa), s.Matrix(2,2,bb))
lift = S.subs(dict(zip(u,list(prod)))).subs(t,aa[0]*bb[3]+aa[3]*bb[0])
assert all(s.expand(e) == 0 for e in lift - (s.Matrix(aa)*s.Matrix(bb).T+s.Matrix(bb)*s.Matrix(aa).T))
print('Theorem 13; Observation 11; Proposition 12; proof p. 19')
print('norms 2, 11; delta 9; fiber 4 versus 2')
print('v =', v.tolist(), '; rank =', J.rank())
print('quadratic forms =', r1, ',', r2, '; difference =', r2-r1)
print('OK')
