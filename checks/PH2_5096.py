from fractions import Fraction as F
from math import e, pi, exp, log
from itertools import product
import sympy as s

# Both conditional laws are the same normalized Gaussian. Its Fourier
# transform identifies the law; the policy enters only via its total mass.
u, v, p, q, a, b = s.symbols('u v p q a b', real=True)
normal = s.exp(-(u**2 + v**2)/2)

def flow(prob):
    return (normal, s.simplify((1-prob)*normal + prob*normal))

def reward(action):
    return -s.Min(1, abs(action))

assert s.solveset(reward(a), a, domain=s.S.Reals) == s.FiniteSet(0)
assert reward(a).is_nonpositive
stage = (1-p)*reward(0) + p*reward(1)
assert stage == -p
# a,b now denote expected probabilities of action 1 at times 0,1.
J = stage.subs(p, a) + stage.subs(p, b)
assert J == -a-b and flow(p) == flow(q) == (normal, normal)
identity_model = (normal, normal)
assert flow(p) == identity_model
best = J.subs({a: 0, b: 0})
assert best == 0 and best-J.subs({a: p, b: p}) == 2*p
br = best - 2*reward(0)
assert br == 0 and best - J.subs({a: 0, b: 0}) == 0
# W1 to a point mass has just one coupling.
w1 = (1-p)*abs(0-0) + p*abs(1-0)
assert w1 == p

# Area bounds independent of all sample locations.
n = s.symbols('n', positive=True)
r = 1/(8*s.sqrt(n))
rmax = r.subs(n, 1)
assert s.diff(r, n).is_negative and rmax < F(1, 2)
inner = (1-2*rmax)**2
removed = s.simplify(n*(2*r)**2)
area = inner-removed
assert area >= F(1, 2)
print('inner, removed, remaining:', inner, removed, area)
density = exp(-(1**2+1**2)/2)/(2*pi)
assert density > 1/20 and 2*pi*e < 20
factor = 2*area / 20
assert factor == F(1, 20)
print('exploitability / radius >', factor)

# Check a buffer at the first exceptional iteration, with both inside
# and outside points, including a boundary point.
D = [(F(1, 2), F(1, 2)), (0, 0), (2, 2)]

def dist(x, y):
    return max(abs(i-j) for i, j in zip(x, y))

def policy(x):
    edge = max(0, min(min(i, 1-i) for i in x))
    return min(float(r.subs(n, len(D))), min(dist(x, y) for y in D), edge)

assert sum(-log(1-policy(x)) for x in D) == 0
points = D + list(product([F(i, 4) for i in range(-1, 6)], repeat=2))
for x in points:
    assert 0 <= policy(x) <= 1
    for y in points:
        assert abs(policy(x)-policy(y)) <= dist(x, y)

# Lemma 1, p. 14: k=2, previous policy exact. Lower bound vs exact RHS.
lower = 2*factor*r.subs(n, len(D))
right = 2*br
assert lower > right
print('p. 14: left >', lower, 'right =', right)

# Integral over the unit square <= radius. Sum the geometric majorant.
j = s.symbols('j', integer=True, positive=True)
total = s.summation(r.subs(n, 2**j), (j, 1, s.oo))
assert total < 1
print('imitation sum <=', total)
# At k=2^j, each dyadic block [2^i,2^(i+1)) contributes at most 1.
# For any fixed positive constants the upper/lower ratio tends to zero.
c1, c2 = s.symbols('C1 C2', positive=True)
k = 2**j
upper = (c1*total + c2*j)/k
lower = factor*r.subs(n, k+1)
assert s.limit(upper/lower, j, s.oo) == 0
for expr in (lower, upper.subs({c1: 1, c2: 1})):
    print('k=2^32:', expr.subs(j, 32).evalf())
assert lower.subs(j, 32) > upper.subs({c1: 1, c2: 1, j: 32})
print('OK')
