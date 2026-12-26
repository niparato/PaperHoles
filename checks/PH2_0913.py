from fractions import Fraction as F
from math import ceil, exp, log, sqrt

d, K, L = 2, 3, 1
x = [(F(1), F(0)), (F(9998,10000), F(0)), (F(0), F(1))]
theta = (F(8,10), F(1,10))
eps, delta, sigma = F(1,10000), F(1,20), 1
y = [sum(a*b for a,b in zip(v,theta)) for v in x]
assert all(sum(a*a for a in v) <= 1 for v in x)
assert x[0][0]*x[2][1]-x[0][1]*x[2][0] != 0
assert sum(t*t for t in theta) == F(65,100) < 1 and all(theta)
assert 0 < delta < F(1,4) and eps > 0 and sigma > 0
front = [i for i in range(K) if not any(y[j] > y[i] for j in range(K))]
assert front == [0]
star = [max(max(F(0), y[j]-y[i]) for j in front) for i in range(K)]
gaps = []
for i in range(K):
    if i not in front:
        gaps.append(star[i])
    else:
        plus = min((min(max(F(0),y[i]-y[j]), max(F(0),y[j]-y[i])) for j in front if j != i), default=float('inf'))
        minus = min(max(F(0), y[j]-y[i])+star[j] for j in range(K) if j not in front)
        gaps.append(min(plus,minus))
assert gaps == [F(16,100000),F(16,100000),F(7,10)]
thresholds = [max(eps,g) for g in sorted(gaps)[:d]]
bound = sigma**2 / 3 * sum(float(g)**-2 for g in thresholds) * log(3*L/(4*float(delta)))
n = 1214
c = sqrt(2*log(8/float(delta))/n)
nf = ceil(32*float(eps)**-2*log(8/float(delta)))
p = exp(-n*(float(theta[0])-c)**2/2)+exp(-n*(float(theta[0]-theta[1])-2*c)**2/4)
assert float(theta[0]) > c and float(theta[0]-theta[1]) > 2*c
assert p < 5.66e-36
extra = 2*nf*p
assert extra < 1.84e-25 and 2*n+extra < bound
# Two coordinates, two-sided tails, separately for each stage.
assert 4*exp(-n*c*c/2) <= float(delta)/2*(1+1e-14)
assert 4*exp(-nf*float(eps/4)**2/2) <= float(delta)/2
errors = list(y)
assert errors[0] > thresholds[0]/2
print('d=2 K=3 L=1; 0.9998 0.8 0.1 0.0001 0.05')
print('means:', ', '.join(str(float(v)) for v in y))
print('gaps:', ', '.join(str(float(v)) for v in gaps), '0.00008')
print(f'bound {bound:,.2f}; n={n}; c={c:.10f}; N_f={nf:,}')
print(f'probability {p:.12g} < 5.66 x 10^-36; extra {extra:.12g} < 1.84 x 10^-25; 2428; 0.65')
print('OK')
