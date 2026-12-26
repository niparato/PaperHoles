from fractions import Fraction as F
from math import sqrt, tanh, atanh

# Exact moments and the envelopes used in the pathwise hypotheses.
xs = [(F(3,4), -F(1,5)), (F(1,4), F(3,5))]
mean = sum(p*x for p,x in xs)
variance = sum(p*(x-mean)**2 for p,x in xs)
absx = sum(p*abs(x) for p,x in xs)
assert mean == 0 and variance == F(3,25) and absx == F(3,10)
Lp = absx + 2
assert Lp == F(23,10) and F(1,1000)*Lp < 1
# Score envelope alpha=2+x^2, M=|x|+1, L1=|x|+2, L2=0.
Ls = sum(p*(abs(x)+2+4*(abs(x)+1)**2*(1+2+x*x)) for p,x in xs)
assert Ls == F(30043,1250)
assert F(1,1000)*Ls < 1
beta = F(1,100)
delta = F(1,10**8)
V = F(64,25)
pmin = (F(1,5)-F(1,20))*(1-F(1,20)**2)
assert pmin == F(1197,8000)
assert V == (1+max(abs(x) for _,x in xs))**2
A = beta*V+delta
negative = -0.75*float(pmin)/sqrt(float(A+(1-beta)*pmin*pmin))
positive = 0.25/sqrt(float(1-beta))
drift = negative+positive
assert drift < -0.26
assert sqrt(float(1/(1-beta)))/1000 < 0.002
assert atanh(0.2)+0.002 < 0.25 and atanh(0.6)+0.002 < 0.75
first = sum(float(p*x)/sqrt(float((1-beta)*x*x+delta)) for p,x in xs)
assert first < -0.49 and mean == 0
# ELBO curvature is -(1-t^2)(1-3t^2), bounded by 1.
assert 0 < float(F(1,1000)) and 0 < sqrt(float(beta)) < 1
print('3/25 23/10 1/1000 1/100 99/100 10^{-8} 64/25 1197/8000')
print('L^S =', Ls, 'drift bound =', drift, 'first update =', first)
print('0.26 0.49 0.002 0.05 1/4 3/4')
print('OK')
