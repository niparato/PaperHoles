from fractions import Fraction as Q
from math import erf, sqrt, isclose

print('Theorems 5.1 and 5.2, Assumptions 4.1-4.4, Section 5 Step 1, Appendix D.1 p. 17')
a, R2, eps = Q(3, 4), 1, 1
assert Q(1, 2) < a < 1 and R2 > 0 and eps > 0
weights = (0, 2)
assert sum(weights)/2 == 1 and sum((v-1)**2 for v in weights)/2 == 1

# Joint moments of X1 and Y, optionally restricted to Y=-1 and X1>0.
def moment(n, m=0, labels=(-1, 1), positive=False):
    def integral(j):
        return Q(1 - (0 if positive else (-1)**(j+1)), 2*(j+1))
    return sum(y**m * (integral(n)/2 + y*integral(n+1)/4) for y in labels)

assert 0 < Q(1,2)-Q(1,4) < Q(1,2)+Q(1,4) < 1
assert moment(0) == 1
means = [(-1)**z for z in (0, 1)]
negative = moment(0, labels=(-1,))
held = negative/2
zbar = 0
assert held > 0 and 0-zbar == 0  # coefficient in both constraints
print('held-out event', held)
# Independent blocks (X1,Y), (Z,X2); conditional normal variance one.
mu = Q(sum(means), 2)
h1, h2 = moment(2), 1 + Q(sum(t*t for t in means), 2)
assert moment(1)*mu == moment(0,1)*mu == 0 and min(h1,h2)>0
beta = moment(1,1)/h1
assert beta > 0 and beta == Q(1,2)
print('H diagonal', h1, h2, 'theta*', beta, 0)
fp = [moment(0, labels=(-1,), positive=True)/negative for _ in means]
assert fp[0] == fp[1] == Q(3,8)
f0 = Q(1,2)*Q(1,2)/negative
g2 = f0*(means[0]-means[1])/beta
assert g2 == 2
print('FPRs', *fp, 'density at zero', f0, 'g', 0, g2)

def residual(n):
    return moment(n,2)-2*beta*moment(n+1,1)+beta**2*moment(n+2)

s1, s2 = residual(2), h2*residual(0)
assert min(s1,s2)>0 and residual(1)*mu == 0
fourth = moment(4)+2*h1*h2+Q(sum(t**4+6*t*t+3 for t in means),2)
assert fourth >= (h1+h2)**2
# Squared update: absorb the O(eta^2) coefficient into half the drift.
drift = min(h1,h2)
assert drift == Q(1,3) and a < 1
# Summation by parts: k^a times RMS error k^(-a/2), scaled by sqrt(k).
endpoint = a-a/2-Q(1,2)
martingale = (1-a)-1
assert endpoint == -Q(1,8) and martingale == -Q(3,4)
print('drift', drift, 'exponents', endpoint, martingale)
sigma2 = g2**2*s2/h2**2
assert sigma2 == Q(11,6) and sigma2 > 0
print('fourth moment', fourth, 'residual variance', residual(0), 'S diagonal', s1, s2, 'sigma^2', sigma2)

def Phi(x):
    return (1+erf(x/sqrt(2)))/2

def G(w):
    return Phi(1-w)-Phi(-1-w)

target, bound, prob = 2*Phi(1)-1, G(1), 2*Phi(-1)
assert isclose(G(0), target) and isclose(G(-1), bound) and bound < target and prob > 0
print(f'target {target:.6f}, shifted bound {bound:.6f}, gap {target-bound:.6f}, probability {prob:.5f}')
print('OK')
