from fractions import Fraction as F
from math import log, sqrt

m=4
s=F(1,m); n=m**4; M=n*n; Q=s-s**8
# The four terms bound the bad sample event: tail, empty block,
# collisions, and a large signed mean.
tail=n*s**8
empty=1/(1+n*Q)
collision=F(n*(n-1),2*M)*Q**2
cheb=F(1,n)/s**2
bound=tail+empty+collision+cheb
simple=F(1,256)+F(1,33)+F(1,32)+F(1,16)
assert Q>0 and Q>=s/2 and bound<=simple<F(1,4)
assert s-s**8+F(3,4)<1 and m**8>m
# All levels: q >= Q(1-1/n), |d| <= 19s/4.
qmin=Q*(1-F(1,n))
correction=F(19,4)*s/qmin
assert correction<8 and 4+1+correction<13
assert 60-4*(4+1+correction)>0
# A particular registered sample: 128 positive and 127 negative r=0,
# and one positive r=1.
H=F(128-127,256)+F(1,3*256)
a=-H/4; b=s+a
assert abs(H)<=s and a!=0 and b!=0
q=Q*(1-F(1,M)); da=3*a-4*s; db=3*a-s
assert da*(1-q)+(-da*(1-q)/q)*q==0
assert db*(1-q)+(-db*(1-q)/q)*q==0
emp_a=a+H+da
assert emp_a==-4*s and a-emp_a>=15*s/4
assert a-emp_a==F(767,768)
assert b+H+db==0
assert a-emp_a > sqrt(log(8))/16
assert F(3,4)>F(1,2)
# At the proof's fixed-point threshold choose u so c1*u/sqrt(n)=15s/4.
# For every fixed c1, u grows as m; its exponential tends to zero.
# Theorem 3 (tau=1, step 1/(4 tau)=1/4): the empirical gradient at b is 0, so
# theta_t=b for all t>=2. With T=n_k the average of theta_t^2 is at least
# (1-1/T)(9/16)/sqrt(n_k); the theorem gives a constant times 1/T+log(4T)/n_k.
assert -H/4==a and a-emp_a/4==b and b>=3*s/4
coefficient=F(3,4)**2
average=(a**2+(n-1)*b**2)/n
assert average>=(1-F(1,n))*coefficient*s**2 and s**2==F(1,16) and 16**2==n
ratio=[]
for mk in (m,m**8,m**64):
    nk=mk**4
    ratio.append(float((1-F(1,nk))*coefficient*nk/mk**2)/(1+log(4*nk)))
assert ratio[1]>10**7 and ratio[2]>10**73
print('256',n,'65536',M,'60',60,'13',13)
print('15/16',F(15,16),'0.9375',float(F(15,16)))
print('sqrt(log 8)/16',sqrt(log(8))/16,'about 0.09013')
print('1/16 + 1/256 + 1/33 + 1/32 =',simple, float(simple))
print('bad-event bound',float(bound),'good-event probability > 3/4')
print('H',H,'a',a,'b',b,'deviation',a-emp_a)
print('q',q,'mean correction',da*(1-q)+(-da*(1-q)/q)*q)
print('9/16',coefficient,'average of theta_t^2 for T=256:',float(average))
print('Theorem 3, average/(1/T+log(4T)/n_k) is at least, for k=1,2,3:',ratio)
print('OK')
