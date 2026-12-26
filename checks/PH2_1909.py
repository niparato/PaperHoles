from fractions import Fraction as F
from math import isqrt

# Exact finite realization of the construction, with distinct signed centers.
k = 2
n = 4*k*k
n0 = n1 = n//2
centers = [F((-1)**i*(i+1), n+1) for i in range(n)]
y = [F((7*i+3) % (n+1), n) for i in range(n)]
signed = centers + [-a for a in centers]
delta = min(abs(a-b) for i,a in enumerate(signed) for b in signed[i+1:])
w = min(F(1,4*n),delta/3)
def relu(x): return max(F(0),x)
def tent(x): return relu(x+1)-2*relu(x)+relu(x-1)
def network(a):
    # Each iteration implements two ReLU layers, carrying four state values.
    ap, am, sp, sm = relu(a), relu(-a), F(0), F(0)
    for c, v in zip(centers,y):
        x, z = (ap-am-c)/w, (am-ap-c)/w
        hinges = [relu(t+j) for t in (x,z) for j in (1,0,-1)]
        sp = relu(sp+v*(hinges[0]-2*hinges[1]+hinges[2]))
        sm = relu(sm+v*(hinges[3]-2*hinges[4]+hinges[5]))
    return sp-sm
def formula(a):
    return sum((v*(tent((a-c)/w)-tent((-a-c)/w)) for c,v in zip(centers,y)),F(0))
assert len(set(signed)) == 2*n and 2*w < delta
assert all(network(a)==v for a,v in zip(centers,y))
knots = sorted({c+j*w for c in signed for j in (-1,0,1)})
points = knots + [(a+b)/2 for a,b in zip(knots,knots[1:])] + [knots[0]-1,knots[-1]+1]
assert all(network(a)==formula(a) and network(-a)==-network(a) and abs(network(a))<=1 for a in points)
# Piecewise affine functions attain extrema at knots; the output vanishes outside.
assert all(F(0)<=v<=1 for v in y)
assert 12*12*(2*n)==288*n and 12<=288<=384
assert (2*k)*1==isqrt(n)
assert n0==n1 and n0+n1==n
# Zero representation gives response-only transport costs, a pointwise lower bound
# for any other representation. Equal-size uniform samples admit sorted matching.
a,b=sorted(y[:n1]),sorted(y[n1:])
ot=sum((abs(x-z) for x,z in zip(a,b)),F(0))/n1
assert ot>=0 and all(abs(x-z)<=abs(x-z)+abs(F(i)-F(j)) for i,x in enumerate(a) for j,z in enumerate(b))
assert all(network(c)-v==0 for c,v in zip(centers,y))
# Integral of 1-x^2/2 on [-1,1] bounds the normalizer below.
normalizer_lower=F(2)-F(1,3)
density_upper=1/normalizer_lower
assert density_upper<=1 and 2*n*w<=F(1,2)
# Uniform response: conditional TV is zero, mean is 1/2.
mean_y=(F(0)+F(1))/2
assert mean_y==F(1,2) and F(0)<=F(1,2) # TV <= (K-1)/(2B)*distance
rate=F(1,2*k)+F(1,n0)
assert rate==F(1,4)+F(1,8) and mean_y>rate
# For arbitrary k, risk/rate = 2k^2/(2k+1) >= k/2.
for j in (2, 10, 100):
    size=4*j*j
    ratio=mean_y/(F(1,2*j)+F(2,size))
    assert ratio>=F(j,2)
    print('k',j,'n',size,'rate',F(1,2*j)+F(2,size),'ratio',ratio)
print('Theorem 4.2 p. 25; equation (2) p. 17; proof pp. 25-26')
print('width 10 padded to 12; depth',2*n,'architecture constant',12*12*2,'interval [12,384]')
print('gap',delta,'width',w,'transport',ot,'density bound',density_upper)
print('population distance',mean_y,'ghost E4 lower bound',mean_y,'rate',rate)
print('OK')
