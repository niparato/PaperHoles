from fractions import Fraction as F
from math import sqrt
from mpmath import mp
mp.dps = 110
mu=1; lf0=3; lf1=1; lg1=1; lg2=0
Mf=mp.sqrt(2); Lf=2+mp.sqrt(2); Ly=1
Lmu=mp.mpf(1)/2; Lt=1
cb=mp.sqrt(880)*Ly*Mf/Lmu
cd=mp.sqrt(3520*(1+2*Ly**2))*Mf/Lt
Gamma=11*Mf**2/(Lmu*cb)
Phi=max(480,192*2*cb/Gamma)
Psi=max(144*(10+Lmu**2*cb**2/Mf**2),288*cd**2/Mf**2,576*2*cb/Gamma,576*cd**2/Mf**2)
Omega=max(144*(10+Lmu**2*cb**2/Mf**2),288*cd**2/Mf**2,576*2*cb/Gamma,72*Lt**2*cd**2/Mf**2)
ce=1/(6*Lf)+5*Omega
cg=1/(6*Lf)+48*cb**2+25*Mf**2/Lmu**2*Phi
cl=1/(6*Lf)+72*cd**2+90*Mf**2/Lt**2*Psi
c=mp.mpf(10)**72
alpha=lambda t: (c+t)**(-mp.mpf(1)/3)
eta=lambda t: ce*alpha(t-1)**2
assert max(ce,cg,cl)*alpha(1)**2 < 1
assert c >= max(4*Lf,cb*2,2) and alpha(1)*4*Lf < 1
assert lf0 >= 3 and mu == lg1 == 1 and lg2 == 0
assert 3 >= max(abs(-1),abs(3)) and lf1 > 0
assert 0 <= lf0/mu
# The triangular-wave limiting negative-square integral is 1/12.
integral = F(1,4) * (F(0)**3 - F(-1)**3) / 3
assert integral == F(1,12)
print('limit =', integral)
# Exact discrete variations and regret for the first blocks.
a=[]
for n in range(1,101):
    block=[F(3)-4*abs(1-F(r,n)) for r in range(2*n)]
    assert sum(block)==2*n and min(block)>=-1 and max(block)<=3
    a.extend(block)
    if n in (1,2,10,100):
        V=sum(abs(v-u) for u,v in zip(a,a[1:]))
        D=sum((v-u)**2 for u,v in zip(a,a[1:]))
        H=sum((F(1,j) for j in range(1,n+1)),F(0))
        assert V==8*n-F(4,n) and D==32*H-F(16,n*n)
        R=sum((v*v for v in a if v<0),F(0))
        if n==100: assert abs(R/F(len(a))-F(1,12)) < F(1,100)
# The invalid equality in (80), with exact initialization.
d=mp.mpf(-1)
for t in range(2,5):
    d=(1-eta(t))*d+eta(t)*mp.mpf(a[t-1].numerator)/a[t-1].denominator
e=d-1
assert e<0 and a[3]==1 and a[4]==3
cross=2*(1-eta(5))**2*e*(-2)
left=((1-eta(5))*(e-2))**2
right=(1-eta(5))**2*(e**2+4)
assert cross>0 and mp.almosteq(left-right,cross)
# Changed schedule: with h = eta_{t+1} and s = h/(1-h), Young's inequality bounds
# (1-h)^2 (e+q)^2 by (1-h) e^2 + q^2/h.
for h in (F(1,2),F(1,7),F(9,10)):
    s=h/(1-h)
    assert (1-h)**2*(1+s)==1-h and (1-h)**2*(1+1/s)==(1-h)**2/h<=1/h
print('Theorem 2.6 (p. 5); (16), (31), (80) (p. 31), (106), (107)')
print('log10 of c =',mp.nstr(mp.log10(c),4),' largest momentum parameter at t=2:',mp.nstr(max(ce,cg,cl)*alpha(1)**2,4))
print('V_T = 8N - 4/N and D_{x,T} = 32 H_N - 16/N^2 hold for N = 1, 2, 10, 100')
print('c_eta =',mp.nstr(ce,12),'cross =',mp.nstr(cross,12))
print('proof equality sides =',mp.nstr(left,12),mp.nstr(right,12))
print('N=100 T=',len(a),'V=',V,'D=',D,'regret=',R,'ratio=',float(R/len(a)))
print('OK')
