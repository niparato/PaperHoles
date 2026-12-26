from fractions import Fraction as Q
from itertools import product
from math import log, sqrt

N, K, T = 4096, 2, 2
shared, delta, L = Q(3, 4), Q(1, 4), Q(2, 3)
states = (0, 1)
agents = [(states, ('a',), 0) for _ in range(N)]
assert all(s == states and len(a) == 1 and x in s for s, a, x in agents)
assert K > 0 and T == 2 and 0 < delta <= 1
# Every successor vector gets this mass, plus shared/2 at each constant vector.
base = (1 - shared) / 2**N
assert base > 0 and 2**N * base + shared == 1
one = 2**(N-1) * base + shared / 2
p1 = (Q(sum(x for _, _, x in agents), N) + one) / T
print('Theorem 4.2; Assumptions 2.1, 3.1; pp. 16, 17')
print('N, p:', N, (1-p1), p1)
assert p1 == Q(1, 4)


def distance(x, y):
    return abs(x-y) + abs((1-x)-(1-y))


def F(x):
    return 1 - L * distance(x, p1)


# Affine between successive knots; check range, concavity and Lipschitz slopes.
knots = (0, p1, 1)
slopes = [(F(b)-F(a))/(b-a) for a, b in zip(knots, knots[1:])]
assert all(0 <= F(x) <= 1 for x in knots)
assert slopes[0] >= slopes[1] and max(map(abs, slopes)) <= 2*L
print('max distance, slopes:', max(distance(x, p1) for x in knots), *slopes)

bits = list(product(states, repeat=K))
xs = [Q(sum(z), T*K) for z in bits]
diffs = [distance(x, p1) for x in xs]
conditional = sum(diffs)/len(bits)
both = shared**K
lower = both * L * conditional
print('both shared, conditional mean, lower bound:', both, conditional, lower)
assert both == Q(9,16) and conditional == Q(1,4) and lower == Q(3,32)

# Exact expectation over all branches. With m shared episodes, the other
# (K-m)*N coins are independent. Generate binomial multiplicities by recurrence.
finite = Q(0)
mass = Q(0)
for branches in product((0, 1), repeat=K):
    m = sum(branches)
    n = (K-m)*N
    weight = shared**m * (1-shared)**(K-m) / 2**(n+m)
    for z in product(states, repeat=m):
        count = 1
        for j in range(n+1):
            x = Q(N*sum(z)+j, N*K*T)
            finite += weight * count * F(x)
            mass += weight * count
            count = count*(n-j)//(j+1)
assert mass == 1
gap = abs(F(p1)-finite)
arg = 2*T/delta
coef = Q(T*T*2*len(states), K)
bound = L*sqrt(coef*log(arg)/N)
print(f'bound: {L} sqrt({coef} log({arg})/{N}) = {bound:.8f}')
print(f'gap {float(gap):.8f}; guaranteed excess {float(lower)-bound:.8f}')
assert gap >= lower > bound

alpha = delta/T
threshold = sqrt(2*len(states)*log(2/alpha)/(N*K))
matching = [i for i,z in enumerate(bits) if len(set(z)) == 1]
prob = both * Q(len(matching), len(bits))
for i in matching:
    assert distance(T*xs[i], one) == 1 > threshold
    assert diffs[i] == Q(1,2) and abs(F(xs[i])-F(p1)) == L/2 > bound
print(f'eq. (5): threshold {threshold:.8f}, probability >= {prob} > {alpha}')
assert prob > delta > alpha
repair = L*sqrt((len(states)-1)/K)
assert gap <= repair
print('OK')
