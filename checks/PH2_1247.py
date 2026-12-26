from fractions import Fraction as F
from math import comb, factorial, log2, log, sqrt

H,L,U,D=192,64,128,128
z=[F(127,512),F(129,512),F(129,512),F(127,512)]
h,l=F(255,256),F(1,256)
m=[[h,l,h,l],[l,h,h,l]]
means=[sum(a*b for a,b in zip(z,row)) for row in m]
assert sum(z)==1 and all(0<x<1 for x in z+[h,l])
assert means==[F(1,2),F(16511,32768)] and means[1]>means[0]
delta=F(1,2**88)
assert 0<delta<1
first=factorial(16)//(factorial(6)*factorial(4)*factorial(3)**2)
later=(comb(246,60)-comb(246,59))*factorial(496)//(factorial(246)*factorial(125)**2)
p=first*later*z[0]**320*z[1]**192*h**1024
assert p>delta
assert (H,L,U,D)==(192,64,128,128)
c=F(H+L,2*H)
assert c==F(2,3) and F(1,2)/c>F(1,2)
# The endpoint candidate for the optimal allocation reaches the tangent lower bound.
assert H*(2*c-1)==L
assert sqrt(2)-1>0
assert all(t*log(2)<log(2*t)+88*log(2) for t in range(1,90))
assert 5**320>4**320*2**98
lower=320*log(F(5,4)); threshold=98*log(2)
assert lower>threshold
empirical=F(H-L,512)*(h-l)
assert empirical==F(127,512)
print('Theorem 15, p. 16; Appendix G.2, p. 49')
print('127 129 512 255 256 16511 32768 88')
print('16 6 4 3 496 186 60 125 192 64 128 246 1024')
print('90 96 320 5/4 98 2/3 127129129127 60125125 64128128')
print('lower bound about %.8f; threshold about %.8f' % (lower,threshold))
print('log2 probability about %.8f; ratio about %.2f' % (log2(p.numerator)-log2(p.denominator),float(p/delta)))
print('empirical true gap 127/512')
print('OK')
