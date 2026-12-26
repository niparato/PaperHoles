import math
from fractions import Fraction as F

d = 2**36
eps, delta, eta = F(1, 8), F(1, 4), 1
k = d**eta
alpha = eps * F(k, d)
zeta = 4 * eps * d
w = math.ceil(10 * math.log(d))
rounds = math.ceil(math.log2(zeta / alpha))
delta_prime = delta / (w * rounds)
r0 = math.ceil(math.log(12 / float(delta_prime)))
r = r0 if r0 % 2 else r0 + 1
assert 0 < eps < 1 and 0 < delta < 1 and 0 <= eta <= 1
assert k == d and zeta > 2 * alpha and w >= 10 * math.log(d)
assert 1 + 15 == 16 and 1 > 0
radii = [alpha * 2**i for i in range(8)]
thresholds = [F(5, 2) * x*x for x in radii]
mean = 15**2
assert thresholds[6] == 160 and thresholds[7] == 640
assert all(t <= mean - 65 for t in thresholds[:7]) and thresholds[7] >= mean + 65
ceil_f = lambda x: (x.numerator + x.denominator - 1) // x.denominator
batch_sizes = [ceil_f(3200*d*max(1/x**2, F(1,9), F(8,9)/x**2)) for x in radii]
n = ceil_f(F(3200*d, 9))
allocated_batch = ceil_f(3200*d*max(1/alpha**2, 1/alpha, 1))
allocated_rounds = 1 + math.ceil(math.log(12 / float(delta_prime)))
assert min(batch_sizes) >= n and max(batch_sizes)*r <= allocated_batch*allocated_rounds
variance = F(4*((d+255)**2+d+65535), n*(n-1)) + F(460800, n)
prob_bad = w * len(radii) * r * variance / 65**2
assert r == 15 and prob_bad < F(1, 1000)
lam = 2*w*math.isqrt(d)*radii[-1]
norm = 15*d
assert math.isqrt(d)**2 == d and lam < eps*d and lam < norm
bound = 1 + lam/d
assert bound == F(4221,4096)
phi = lambda x: (1 + math.erf(x/math.sqrt(2)))/2
tv = 2*phi(2/math.sqrt(float(bound))) - 2*phi(0.5)
assert tv > float(eps) and 1-float(prob_bad) > 1-float(delta)
left = norm**2
right = d*mean
assert left == d*right and left > right
# With |B| for sqrt(|B|) the radius is at least 2*w*k*alpha = 20*eps*(D-1)*log(D)*D**h/(K-1), K = ceil(D**h) < D**h + 1,
# hence at least 20*eps*(D-1)*log(D) > eps*D in every dimension D >= 2 and for every eta = h > 0.
for D in (2, 3, 10, 1000, 10**6, d):
    for h in (j/100 for j in range(1, 101)):
        K = math.ceil(D**h)
        assert 20*(D-1)*math.log(D)*D**h/(K-1) > D
print(f'd={d}, 2^36, 2^18={math.isqrt(d)}, spike={15}, eigenvalue={1+15}, blocks={w}, 10 log d={10*math.log(d)}, mean={mean}, thresholds={thresholds[6]}, {thresholds[7]}, trace offsets={16**2-1}, {16**4-1}, variance coefficient={8*16**2*15**2}, 3200, gap=65, batches={r}, probability > {1-0.001}')
print(f'lambda={int(lam):,}; epsilon*d={int(eps*d):,}; norm={norm:,}; 4221/4096')
print(f'TV about {tv:.9f}; excess about {tv-float(eps):.9f}; union bound={float(prob_bad):.12g}')
print(f'proof sides: {left}, {right}; ratio={left//right}; lower-bound variance factor={n}; rounds={rounds}')
print('OK')
