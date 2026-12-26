from fractions import Fraction as F
from math import isqrt, log, e
from decimal import Decimal

K, N, upper = 10**8, 10000, 7500
codes = (0, 1)
encoders = {(0, 1)}  # outputs on the two halves
M, H = len(codes), len(encoders)
g, = encoders
assert all([c for c in codes if abs(z-c) == min(abs(z-a) for a in codes)] == [z] for z in g)
p = F(1, 2*K)
assert p > 0 and 2*K*p == 1
v, half = F(55, 100), F(1, 2)
a, b = F(9, 10), F(1, 10*K)
assert 0 < half < v < 1 and min(a, b) > 0
L = a + b*K  # diameter, attained between opposite corners
assert L == 1

def dec(x):
    return Decimal(x.numerator)/Decimal(x.denominator)

# log(1/delta) = 1 for delta = exp(-1)
delta = 1/e
assert 0 < delta < half and log(1/delta) == 1
rad = 1 + int(log(H))
assert H == 1 and isqrt(rad)**2 == rad and isqrt(N)**2 == N
t = F(isqrt(rad), isqrt(N))
pair_limit = M*(F(1, isqrt(N))+t)
eps = L*pair_limit
assert eps == F(4, 100)
print('Corollary 3.3; Proposition 6.5; p. 20 (28), (29)')
print('K=10^8 =', K, 'N=', N, 'upper=', upper, 'epsilon=', dec(eps))
collision = F(N*(N-1), 2)*K*p*p
radius = min(N*K*p-3, upper-N*K*p)
exponent = 2*radius**2/N
assert radius > 0 and exponent.denominator == 1 and e > 2
prob = 1-collision-F(2, 2**int(exponent))
assert prob > F(7, 8) > delta
print('repeat <=', dec(collision), 'Hoeffding: 2e^(-%s)' % exponent, 'event >', dec(F(7, 8)))

# Coordinate blocks (multiplicity, absolute difference).
def dist(*blocks):
    assert sum(n for n, x in blocks) == K
    assert all(n > 0 and 0 <= x <= 1 for n, x in blocks)
    return a*max(x for n, x in blocks)+b*sum(n*x for n, x in blocks)

r1 = dist((1, 1-v), (K-1, v))
assert r1 == v-F(1, 100*K)
base = a-v
floor = (K-upper)*p*base
assert floor > eps and 1-F(upper, K) > pair_limit
for m in range(3, upper+1):
    pi = (F(m, N), F(N-m, N))
    assert min(pi) > 0 and sum(pi) == 1
    seen = dist((1, 1-half), (m-1, half), (K-m, 0))
    unseen = dist((1, 1), (m, half), (K-m-1, 0))
    second = dist((m, v-half), (K-m, v))
    assert seen == F(45, 100)+F(m, 20*K)
    assert unseen == a+F(m+2, 20*K)
    assert seen < r1 < unseen and second > dist((K, 0)) == 0
    s = m*half
    assert -a+b*(m-2) < 0 < b*(m-2)
    assert m*seen == a*max(m-s, s)+b*(m+(m-2)*s)
    emp = pi[0]*(seen-min(seen, r1))+pi[1]*(0-min(second, 0))
    pop = m*p*(seen-min(seen, r1))+(K-m)*p*(unseen-min(unseen, r1))+K*p*(0-min(second, 0))
    assert emp == 0 and abs(pop-emp) > floor
    assert pop == (K-m)*p*(F(35, 100)+(F(11, 100)+F(5, 100)*m)/K)
    empirical = (pi[0], 0, 0, pi[1])
    population = (m*p, (K-m)*p, 0, K*p)
    assert sum(population) == sum(empirical) == 1
    l1 = sum(abs(x-y) for x,y in zip(empirical, population))
    assert l1 >= 2*population[1] == 1-F(m, K) > pair_limit
print('v', dec(v), 'weights', dec(a), dec(K*b), '/K')
print('seen:', dec(a*half), '+ m/(20K); unseen:', dec(a), '+ (m+2)/(20K); other:', dec(v), '- 1/(100K)')
print('difference:', dec(base), '+ (', dec(b*K+K*(v-r1)), '+', dec(b*K*half), 'm)/K')
print('empirical', emp, 'population >', dec(floor), 'excess >', dec(floor-eps))
print('pair L1 >=', dec(1-F(upper, K)), 'vs', dec(pair_limit))
print('OK')
