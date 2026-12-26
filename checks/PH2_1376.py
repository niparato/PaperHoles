from fractions import Fraction as F
from math import log, sqrt
import sympy as s

# Algebraic identities valid throughout the family A >= 4.
a, m = s.symbols('a m', positive=True)
n = a*a+1
b = a*a+a**-2
c = a+a**-1
d = a*a+1
lam = b-c/(2*n)
t = s.factor((b-lam)/d)
assert s.simplify(t-1/(2*n*a)) == 0
assert s.simplify(c/d-1/a) == 0
# The nonzero stationary coefficient is (c*m+b-lambda)/(d+2*a*m).
u = (c*m+b-lam)/(d+2*a*m)
assert s.factor(s.diff(u,m)) != 0
assert s.simplify(s.diff(u,m) - (c*d-2*a*(b-lam))/(d+2*a*m)**2) == 0

A=1024
N=A*A+1
b=F(A*A)+F(1,A*A)
c=F(A)+F(1,A)
d=F(N)
lam=b-c/F(2*N)
ts=(b-lam)/d
gamma=F(2,A)
g=F(1,A*A)
assert lam>0 and ts==F(1,2*N*A) and ts<=gamma
# Denominator positive and stationary w^2 increases with m; its maximum is at m=1.
assert d-2*A>0
assert c*d-2*A*(b-lam)>0
umax=(c+b-lam)/(d+2*A)
assert 0<umax<=gamma
assert gamma*(A+1)<=2*A
assert gamma*(A+1)+A+g<=2*A
assert 2*sqrt(float(gamma))*(A+1)<=4*A and 2*(A+1)<=4*A
# Equation (23) and (24).
e1=16*gamma**2*max(F(1), F(1,4)*(1+g*g/gamma**2)*(1+1))
e2=4*(4*A)*(2*A)*max(F(1), F(2)+F(2), 8*ts, 8*ts)
assert e1==F(64,A*A) and e2==128*A*A
assert gamma*e2==256*A
B1=4*(gamma**2+2*g*g)
assert B1==F(16,A*A)+F(8,A**4)
# P(|sum X| >= sqrt(N)/2) >= (3/4)^2/(3-2/N), split by symmetry.
prob=F(9,16)/(3-F(2,N))/2
assert prob>F(3,32)>F(1,16)
# On the event, optimizer term is negative and the gap exceeds this bound.
assert 1/(2*sqrt(N))>1/(2*N)
S=float(e1)*sqrt((log(256*A)*log(N)+log(16))/N)
lower=A/(128*sqrt(log(256*A)*log(N)+log(16)))
assert (1/(2*A*sqrt(N)))/S >= lower*(1-1e-14)
# Evaluate both sides and the risk gap on a concrete sample (all X_i=-1).
sample_m=F(-1)
gap=abs(sample_m)/A
opt=ts*c*(sample_m+F(1,2*N))
emp_polar=(b+c*sample_m)/lam
assert emp_polar>=0 and lam*ts*(emp_polar-1)==opt and opt<0
pop_loss=(F(A*A)+g*g)/2
emp_loss=(F(A)-g)**2/2
assert pop_loss-emp_loss==gap
# Moment and epsilon-range checks for the proof application.
eps=4*S
ratio=eps/float(B1)
assert 0<ratio<=1
assert s.limit(16*s.sqrt((s.log(256*a)*s.log(n)+s.log(16))/n)/(1+1/(2*a**2)), a, s.oo)==0
print('epsilon/B1',ratio)
print('sample m',sample_m,'gap',gap,'optimization',opt,'positive part',max(opt,0),'statistical',S)
print('convex risk gap at w=0',pop_loss-emp_loss,'proof scale B1',B1)
print('A',A,'N',N,'delta 1/16 probability >= 3/32',float(prob))
print('t*',ts,'lambda',lam,'stationary maximum',umax,'gamma',gamma)
print('epsilon1 64/A^2',e1,'epsilon2 128A^2',e2,'log argument 256A',256*A)
print('B1 16/A^2+8/A^4',B1,'S',S,'ratio lower A/128...',lower,'epsilon',eps)
print('moment E S^2=N; E S^4=3N^2-2N; positive-part optimization = 0')
print('OK')
