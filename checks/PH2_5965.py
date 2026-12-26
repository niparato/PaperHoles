from sympy import Matrix, Rational as R, symbols, eye, factor, cancel, diff, sqrt, simplify, solve
from itertools import product

x, y, t = symbols('x y t', real=True)
pi = Matrix([[1-x, x], [1-y, y]])
rho = Matrix([[R(1, 2), R(1, 2)]])
c = [Matrix([[6, 4], [1, 9]])/10, Matrix([[4, 6], [9, 1]])/10]
S, A = pi.shape
assert sum(rho) == 1 and min(rho) >= 0
assert all(0 <= z <= 1 for m in c for z in m)
assert all(sum(row) == 1 and min(row) >= 0 for i in range(S) for z in (0, 1)
           for row in [pi.row(i).subs({x:z, y:z})])
q = [R(1, 2)+t/4, R(1, 2)-t/4]
p = Matrix([[1-z, z] for z in q])
assert all(sum(p.row(i)) == 1 for i in range(A))
assert p.diff(t, 2).is_zero_matrix and p.diff(t)[0, 1] != 0
ends = [z.subs(t, e) for z in p for e in (-1, 1)]
lo, hi = min(ends), max(ends)
assert 0 < lo < hi < 1
P = (pi*p).applyfunc(factor)
a, b = P[0, 1], P[1, 0]
h = factor(a+b)
d = Matrix([[b, a]])/h
assert (d*P-d).applyfunc(cancel).is_zero_matrix and cancel(sum(d)) == 1
cost = Matrix([sum(pi[i,j]*p[j,k]*c[i][j,k] for j,k in product(range(A),range(S))) for i in range(S)])
J = cancel((d*cost)[0])
D = y-x
assert cancel(J-R(1,2)-(6*t*D+t**2*(2+x+y-12*x*y))/(80*h)) == 0
origin = {x:0, y:0}
other = {x:1, y:1}
base = cancel(J.subs(t,0))
f, g = [factor(J.subs(z)) for z in (origin, other)]
k, l = [cancel((w-base)/t**2) for w in (f,g)]
assert k.is_number and l.is_number and k > 0 > l and base.is_number
value = f.subs(t,1)
assert value == f.subs(t,-1) and g.subs(t,0) == base
print('cost units 1/10; transitions',lo,hi,'h =',h,'J - base =',factor(J-base))
print('numerator over 80 h:', cancel((J-base)*80*h))
print('base, corner quadratic coefficients, value, gap:',base,k,l,value,value-base)

# Table 2. Bound the two-step distance and inverse norm over all rows.
u, v = symbols('u v', positive=True)
s = u+v
Q = Matrix([[1-u,u],[v,1-v]])
B = Matrix([[v,u],[v,u]])/s
assert (Q**2-B-(1-s)**2*(eye(S)-B)).applyfunc(cancel).is_zero_matrix
F = (eye(S)-Q+B).inv()
assert (F-eye(S)-(1-1/s)*(B-eye(S))).applyfunc(cancel).is_zero_matrix
z = symbols('z', positive=True)
assert factor(z**2-(z-lo)) == (2*z-1)**2/4
# max(u,v) <= min(s^2, hi). Monotone upper bounds on each half.
left, right = 2*z*(1-z)**2, 2*hi*(z-1)**2/z
assert simplify(diff(left,z)-2*(1-z)*(1-3*z)) == 0 and 2*lo > R(1,3)
assert simplify(diff(right,z)-2*hi*(z-1)*(z+1)/z**2) == 0
assert left.subs(z,2*lo) <= R(1,4) and right.subs(z,2*hi) <= R(1,4)
corner = {x:1,y:0,t:1}
assert a.subs(corner) == b.subs(corner) == lo
Q0, B0, F0 = [m.subs({u:lo,v:lo}) for m in (Q,B,F)]
assert sum(abs(w) for w in (Q0-B0).row(0)) > R(1,4)
tmix = 2
C = max(sum(abs(w) for w in F0.row(i)) for i in range(S))
assert C == 1+2*(1-2*lo)
assert {d[1].subs(origin).subs(t,e) for e in (-1,1)} == {lo,hi}
M = hi/lo
cd = cj = 7*tmix
cv = 2*C+cd*S*C+C**2*S+cd*C**2*S
cq = cj+cv
L = 7*tmix*sqrt(A)
ell = 4*cq+28*tmix*cd*S
lam = 1/(2*ell)
print('Table 2: mix, C, M, L, ell, lambda',tmix,C,M,L,ell,lam)

r2 = x**2+y**2
assert ((pi-pi.subs(origin)).norm()**2-2*r2).expand() == 0
active = [J.subs(t,e) for e in (1,-1)]
avg = sum(active)/2
# numerator >= -6*r2, denominator >= 60
assert cancel((avg-value)*80*(1-D**2/4)-(x+y-6*r2+R(7,2)*D**2)) == 0
mind = 80*(1-R(1,4))
loss = R(6,mind)
assert loss == R(1,10) and lam > 0
lower = (1/lam-loss)*r2
assert 1/lam-loss > 0 and lower.subs(origin) == 0
assert avg.subs(origin) == value
# The lower bound is attained at its unique zero.
zeros = solve([diff(lower, w) for w in (x, y)], [x, y], dict=True)
assert zeros == [origin]
prox = pi.subs(zeros[0])
grad = (pi.subs(origin)-prox)/lam
rhs = (M*sqrt(S*A)+L/(2*ell))*grad.norm()
assert value-base > rhs
G = [Matrix([diff(w,i).subs(origin) for i in (x,y)]) for w in active]
mid = (G[0]+G[1])/2
assert min(mid)>0
print('average denominator lower bound',mind,'Moreau RHS',rhs)
for w in G+[mid]:
    support = max(-w.dot(Matrix(z)) for z in product((0,1),repeat=S))
    print('gradient',tuple(w),'support',support,'scaled (17)',M*support)
    if w == mid:
        assert support == 0
    else:
        assert support > 0 and M*support > M*sqrt(S*A)*grad.norm()
print('Theorem 3.4 p. 5; (14) p. 18; (16)-(18) p. 22')
print('OK')
