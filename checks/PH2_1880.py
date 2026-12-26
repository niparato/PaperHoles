from fractions import Fraction as F
from decimal import Decimal, getcontext
import sympy as s
getcontext().prec = 60
q=40; n=2**q; M=4*n*n; eta=F(1,n); a=F(1,12); T=342; tau=a*T
x=s.symbols('x', nonnegative=True)
H=6*x**2-4*x**3; Y=2*x**3-x**4; D=s.Rational(24,5)*x**5-6*x**6+s.Rational(12,7)*x**7
assert s.diff(Y,x)==H and s.expand(s.diff(D,x)-s.diff(H,x)*Y)==0
assert Y.subs(x,1)==1 and H.subs(x,1)==2 and D.subs(x,1)==s.Rational(18,35)
assert s.integrate(H**2,(x,0,1))==s.Rational(52,35)
h=s.symbols('h', nonnegative=True); shape=1+h+3*h*h/4
assert shape.subs(h,s.Rational(2,3))==2
assert s.expand(s.diff(shape,h)**2-(1+3*(shape-1)))==0
assert s.integrate(s.diff(shape,h)**2,(h,0,s.Rational(2,3)))==s.Rational(14,9)
P=eta**2+sum(F(14,9)*(2**j*eta)**2 for j in range(1,q))
U=eta**2*(3-F(18,35))
V=eta**2*(F(52,35)+2)+sum(F(14,9)*(2**j*eta)**2 for j in range(1,q))
assert P==F(14,27)-F(29,27)*eta**2 and U==F(87,35)*eta**2 and V==P+U
assert tau==F(5,2)+(q-1)*F(2,3) and tau*eta<1 and M>=2*n
assert a*(F(3,2)+P+F(1,2)+5*eta**2)<F(1,2)
assert a*(2+90*eta)<1 and a*(3+192*5+2*16*10+44)<120
avg=a*(tau*eta+V); trace=n*a*(tau+V)
assert avg<1 and a*(tau+V)<T
R=a*(tau*eta+P); lhs=R/2
D0=lambda f: Decimal(f.numerator)/Decimal(f.denominator)
correction=Decimal(4*T)*(Decimal(6*n)*Decimal(2*n).ln()).sqrt()+Decimal(8*T)
rhs=(D0(trace)+correction).sqrt()/Decimal(n)
lower=D0(n*n*lhs*lhs-trace)
assert D0(lhs)>rhs and lower>correction
print('40 12 342 57 14 27 29 87 35 120 16 24', q-1)
print('LHS', format(D0(lhs), '.18f')); print('RHS', format(rhs, '.22f')); print('gap', format(D0(lhs)-rhs, '.18f'))
print('off diagonal lower',lower,'about',f'{lower:.4e}')
print('proof bound',correction,'about',f'{correction:.2e}')
k=s.symbols('k', integer=True, positive=True)
N=2**k
runtime=s.expand((s.Rational(5,2)+(k-1)*s.Rational(2,3))/a)
assert runtime==8*k+22 and runtime.subs(k,q)==T
distinct=1-N*(N-1)/(2*4*N**2)
assert s.simplify(distinct-s.Rational(7,8)-1/(8*N))==0
delta=F(1,2)
assert distinct.subs(k,q)>delta
gap=(1-1/(4*N))*a*(a*runtime/N+s.Rational(14,27)-29/(27*N**2))
assert gap.subs(k,q)==(1-F(n,M))*R
limit=s.limit(gap,k,s.oo)
assert limit==14*a/27>0
gamma_sq=4*(n*n*avg)*trace/n**4
assert gamma_sq<=F(4*T*T,n)
print('T =',runtime,'distinct probability lower bound',distinct.subs(k,q),'gap limit',limit)
print('OK')
