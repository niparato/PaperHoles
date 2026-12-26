from itertools import product
import sympy as s

x, q, y, Y, t = s.symbols('x q y Y t', real=True)
h = s.Rational(1, 2)
p0, p1 = 0, -h
leaves = [(1-x, p0, 0), (x*(1-x), p1, 0)]
for a, b, c, e in product(range(2), repeat=4):
    i, j = a+b, c+e
    prob = x**2*q**i*(1-q)**(2-i)*y**j*(1-y)**(2-j)
    pay = -s.Rational(9, 16)+3*j*h/4-int(j == 2)*h/2+i*h/2+i*j*h/2-int(i == 2)
    leaves.append((prob, pay, -j*h))
assert len(leaves) == 18 and s.expand(sum(p for p, _, _ in leaves)) == 1
print('Theorem 5.1(ii), Appendix D p. 17, (36)-(38), proof p. 26')
print(len(leaves), 'leaves; first late payoff', leaves[2][1])
u, v = [s.expand(sum(row[0]*row[k] for row in leaves)) for k in (1, 2)]
H = s.cancel((u-(1-x)*p0-x*(1-x)*p1)/x**2)
J = s.cancel(v/x**2)
A, = s.solve(H.diff(q), q)
M = s.expand(H.subs(q, A))
assert A == h/2+y*h and M == y-h and s.expand(H-M+(q-A)**2) == 0
assert s.expand(u+x*h-x**2*(y-(q-A)**2)) == 0 and J == -y
assert p1 < p0 and M.subs(y, 0) < p0 < M.subs(y, 1)
assert H.diff(q, 2) < 0 and H.diff(q, y) > 0 and A.diff(y) > 0
for b in (0, 1):
    assert 0 < A.subs(y, b) < 1
    assert H.diff(q).subs({q:0,y:b}) > 0 > H.diff(q).subs({q:1,y:b})

# Affine functions attain their extrema at corners.
def maximum(f, variables):
    assert s.Poly(f, *variables).total_degree() <= 1
    return max(f.subs(dict(zip(variables, z))) for z in product((0,1), repeat=len(variables)))

assert -maximum(-H.diff(y), (q,y)) == h/2
ux, uq, vy = u.diff(x), u.diff(q), v.diff(y)
assert vy == -x**2 and J.diff(y) < 0
assert s.expand(ux.subs(y,0)+h+2*x*(q-h/2)**2) == 0
assert [f.subs(x,0) for f in (ux,uq,vy)] == [-h,0,0]
assert u.subs(x,0) == v.subs(x,0) == 0
print('joint KKT: x=0, free q,y; maximum late payoff', M)
# Homogeneous selector is the squared norm of an invertible linear map.
r = s.Matrix([h]*4+[2,-1])
B = s.eye(7)
B[1:,0] = -r
assert B.det() != 0
z = s.Matrix([1,x,1-x,q,1-q,y,1-y])
f = (B*z).dot(B*z)
assert f.diff(y) == 4*y-8 and maximum(f.diff(y),(y,)) == -4
assert s.solve(f.diff(q), q) == [h]
cut = s.expand(u.subs({x:1,q:A.subs(y,Y)})-u.subs(x,0))
assert s.expand(cut-y+h+(Y-y)**2/4) == 0
assert maximum(-cut.diff(y),(y,Y)) < 0
assert s.expand(cut.subs(y,h)+(Y-h)**2/4) == 0
assert cut.subs(y,Y).expand() == Y-h
# Parameterize d = (1+t)^2-1 for t>0; next gap is t^2.
d = s.expand((1+t)**2-1)
assert s.expand(cut.subs({Y:h+d,y:h+t**2})) == 0
assert s.expand(d-t**2) == 2*t
assert M.subs(y,1) > 0
print('cut', cut, 'next gap', (s.sqrt(1+M.subs(y,1))-1)**2, 'after first cut')
print('OK')
