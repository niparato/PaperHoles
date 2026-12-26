from itertools import product
import sympy as s

x,z,e,b,t=s.symbols('xi zeta eta beta t', real=True)
q=s.Rational
rows=[s.Matrix([[0,q(1,4)+z-2*e,q(5,16)-3*z/4+e,q(7,16)-z/4+e]]),s.Matrix([[0,q(1,4)+z+2*e,q(5,16)-3*z/4-2*e,q(7,16)-z/4]])]
for zz,ee in product([0,q(1,8)],[-q(1,16),q(1,16)]):
    for row in rows:
        vals=[v.subs({z:zz,e:ee}) for v in row]
        assert sum(vals)==1 and all(0<=v<=1 for v in vals)
P=s.Matrix.vstack(s.Matrix([[1-x,x,0,0]]),b*rows[0]+(1-b)*rows[1],s.Matrix([[0,0,1,0]]),s.Matrix([[0,0,0,1]]))
V=(s.eye(4)-P/2).inv()*s.Matrix([0,0,0,2])
V=[s.factor(v) for v in V]
expected=(7-4*z+16*b*e)/(7-4*z-8*e+16*b*e)
assert s.simplify(V[1]-expected)==0
assert s.simplify(V[0]-x*expected/(1+x))==0
rho=V[0]
assert rho.subs(x,0)==0 and s.simplify(rho.subs({x:q(1,2),z:q(1,8),e:0})-q(1,3))==0
for X,Z in [(0,0),(q(1,2),q(1,8))]:
    dx=s.factor(s.diff(V[0],x).subs({x:X,z:Z,e:0})/2)
    dz=s.factor(s.diff(V[1],z).subs({x:X,z:Z,e:0})/8)
    assert dx==(q(1,2) if X==0 else q(2,9)) and dz==0
    print('directional derivatives:',dx,dz)
diff=s.factor(rho.subs(b,0)-rho.subs(b,1))
assert s.simplify(diff-128*x*e**2/((1+x)*(7-4*z-8*e)*(7-4*z+8*e)))==0
assert 7-4*q(1,8)-8*q(1,16)==6
point={x:q(1,2),z:0,e:q(1,16)}
a=rho.subs({**point,b:0}); c=rho.subs({**point,b:1})
assert (a,c,a-c)==(q(14,39),q(16,45),q(2,585)) and a>c
# The parameter-to-row map is injective and the line meets its interior.
assert s.Matrix([[s.diff(v,z),s.diff(v,e)] for row in rows for v in row]).rank()==2
assert 0<q(1,16)<q(1,8) and -q(1,16)<0<q(1,16)
print('bounds: 1/2 1/8 -1/16 1/16; midpoint 1/16')
print('rows: 1/4 5/16 3/4 7/16')
print('V1:',expected,'rho:',rho)
print('P1 and P2 returns: 0 1/3; direction 1/2 1/8')
print('difference:',diff,'minimum denominator factor 6')
print('point:',point,'returns:',a,c,'difference:',a-c)
print('OK')
