from fractions import Fraction as F
from itertools import product
from math import isqrt

power = 200
n = 2**power
c = 2*n + 1
delta = F(1, 2)
assert 0 < delta < 1 and n >= 4 and F(1, 2*n)*(2*n) == 1
Lambda, A = 3, 2
B = Lambda*A
M = (B+1)**2
print('Theorems 4.4, 5.5; Section 3.2; Assumptions 4.1, 4.2; (8) pp. 18, 23')
print(f'n=2^{power}, c={c}, B={B}, M={M}')

# All coordinate types, regardless of the number of distinct inputs.
seen, unseen, negative = (1, 0), (1, -2), (-1, 0)
weights = (seen, unseen, negative)
features = ((1, 0), (1, 1))

def dot(u, v):
    return sum(x*y for x, y in zip(u, v, strict=True))

w2, phi2 = (max(dot(v, v) for v in vs) for vs in (weights, features))
assert w2 == 5 < Lambda**2 and phi2 == 2 < A**2
assert c*min(dot(w, w) for w in weights) > Lambda**2

def loss(s, y):
    return (s-y)**2

# Second difference equals the curvature for a quadratic.
curvatures = {loss(1,y)-2*loss(0,y)+loss(-1,y) for y in (-1,1)}
gamma, = curvatures
assert gamma == 2 > 0
assert max(loss(s,y) for s,y in product((-B,B), (-1,1))) == M
for w in weights:
    y = -1 if w == negative else 1
    assert loss(dot(w, features[0]), y) == 0
emp, miss = (loss(dot(w, features[1]), 1) for w in (seen, unseen))
risk_min = F(n*emp + (2*n-n)*miss, 2*n)
assert emp == 0 and miss == 4 and risk_min == 2
print('seen, unseen, minimum risk:', emp, miss, risk_min)

# Bound log arguments, using e < 3 and bracketing the radical in the ln.
r = isqrt(n)
assert r*r == n
limit = 1000
args = [2/delta, 48*3*n*n*c*c*gamma*M, r*M, 1/delta, n,
        4*B*n*r*c, r*B]
assert all(1 < x < 2**limit for x in args)
assert r > B*gamma and 3 < n and limit < 2**limit  # also log log n
L = limit**2
a, b = 106, 48
root = isqrt(3*gamma*M)+1
assert root**2 > 3*gamma*M and L**2 >= L/2
upper4 = emp + F(3*M*L + 24*M + 384*root*B*(1+L**2), r)
upper5 = 2*emp + F(b*M*7*L + 3*48**2*a*gamma*(B+1)**2*(2+4*L**2)**2, n)
print(f'log < {limit}, L=10^6, a={a}, b={b}, constants 24, 384, 48, root < {root}')
for upper in (upper4, upper5):
    print('RHS at most', upper, float(upper))
    assert upper < 1 and risk_min-upper > 1
assert 0 < 1-delta

# Jensen drops all but four signs. Compare squares to avoid rounding.
sums = [sum(signs) for signs in product((-1,1), repeat=4)]
mean = F(sum(map(abs, sums)), len(sums))
assert mean == F(3,2)
true_lower = Lambda*mean/n
pooled_upper_sq = F(Lambda**2*n*c*A**2, (n*c)**2)
assert true_lower == F(9,2*n) and true_lower**2 > pooled_upper_sq == F(B**2,n*c)
print('four signs:', len(sums), 'mean absolute sum:', mean)
print('separate lower:', true_lower, 'pooled upper squared:', pooled_upper_sq)
print('OK')
