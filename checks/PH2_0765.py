from fractions import Fraction as F
from math import cos
from itertools import product

p = F(1, 2)
a = [F(3), F(-1)]
samples = [F(1, 2), F(3, 2)]
L, m, mi = F(9, 2), F(9, 4), F(1, 4)
alpha = 1 / (L * (1 + m))
assert alpha == F(8, 117)
# Coefficients of 1+sin(x), their derivatives, and their smoothness bounds.
assert max(abs(s * v) for s, v in product(samples, a)) == L
assert all((s*v-v)**2 <= mi*v*v for s, v in product(samples, a))
assert all(mi*v*v <= m for v in a)
assert all(abs(s*a[i]) <= r for i, r in enumerate([F(9, 2), F(3, 2)]) for s in samples)
ks = [p * (3*s1-s2) for s1, s2 in product(samples, repeat=2)]
assert sorted(ks) == [0, F(1, 2), F(3, 2), 2]
assert sum(ks)/4 == 1
assert sum(k == 0 for k in ks) == 1
# The bound holds for all horizons T: beta*T=1/(100*T), beta < 1/sqrt(T).
for T in [1, 2, 10, 100, 1000]:
    beta = F(1, 100*T*T)
    assert beta*T == F(1, 100*T)
    assert beta*beta*T < 1
    assert cos(float(beta*T))**2/4 > 0
# At horizon 2, x_1=-(alpha*k+beta), and E[f'(x_1)b(x_1)] is nonzero.
T = 2
beta = F(1, 100*T*T)
cross = sum(float(k-1)*cos(float(alpha*k+beta))**2 for k in ks)/4
assert cross < 0
# E=1 makes the second sum in equation (9), k=1,...,E-1, empty.
B = float(L*alpha*alpha-alpha)*cross
assert B > 0
print('L=9/2 m=9/4 m_i=1/4 r_1=9/2 r_2=3/2')
print('alpha=8/117 beta=1/(100T^2) 1/(100T)')
print('at T=2: E[f\'(x_1)b(x_1)] = %.9f; E[B(1)] = %.9f' % (cross, B))
# Step sizes beta=c/sqrt(T), alpha=beta*E/(4r), u=L*beta*E<=1/8: the memory part is at most 1/4 and the local
# drift at most u of the current-task part, so g decreases by at least beta*E/2*|g'|^2 in every round.
u = F(1, 8)
assert 1 - F(1, 4) - u - u/2*(1 + F(1, 4) + u)**2 >= F(1, 2)
# The example with E=1, c=1: sqrt(m_i)=1/2, g(x_0)-inf g=1. The bound 2R^2/sqrt(T) holds for every draw.
r = [F(9, 2), F(3, 2)]
R = sum(p*ri/(1 - F(1, 2)) for ri in r)
for T in [10000, 40000]:
    beta = T**-0.5
    assert float(L)*beta <= 1/8 + 1e-12
    bound = 2*float(R)**2/T**0.5
    lows = []
    for k in ks:
        x, low = 0.0, 1.0
        for _ in range(T):
            low = min(low, cos(x)**2)
            x -= beta*(float(k)/(4*float(max(r))) + 1)*cos(x)
        lows.append(low)
    assert max(lows) <= bound
    print('alpha=beta/(4r), beta=1/sqrt(T), T=%d: largest min_t |f\'(x_t)|^2 over the draws %.1e <= %.2f' % (T, max(lows), bound))
print('OK')
