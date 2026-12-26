from itertools import product
from sympy import Matrix, Rational, Symbol, diff, exp, eye, log, simplify, solve, sqrt

# Full two-level Haar basis: mean, coarse detail, fine details.
H = Matrix([[1, 1, 1, 1], [1, 1, -1, -1],
            [sqrt(2), -sqrt(2), 0, 0], [0, 0, sqrt(2), -sqrt(2)]]) / 2
assert H * H.T == eye(4)
a, b = Matrix([0]*4), Matrix([4, 4, -4, -4])


def distance(x, z):
    return (H * (x-z)).norm(1)


assert H * (b-a) == Matrix([0, 8, 0, 0])
d = distance(a, b)
c, kappa = 1, 2
assert c >= 0 and kappa > 0 and d == 4*kappa
k, M, eps, er, delta = 1, 1, Rational(1, 8), 0, 0


def f(x):
    return min(1, distance(x, a)/8)


def loss(y, v):
    return abs(y-v)


points = (a, b)
labels = (0, 0)
for x, z in product(points, repeat=2):
    assert 0 <= f(x) <= 1 and abs(f(x)) <= M
    assert abs(f(x)-f(z)) <= eps*distance(x, z)
for y, z, v in product((0, 1), repeat=3):
    assert abs(y) <= M
    assert abs(loss(y, v)-loss(z, v)) <= k*abs(y-z)
    assert abs(loss(v, y)-loss(v, z)) <= k*abs(y-z)

# Each empirical law has one atom, still of weight one given its label.
evaluated, reference = [[(x, y)] for x, y in zip(points, labels)]
for law in (evaluated, reference):
    assert [x for x, y in law if y == 0] == [law[0][0]]
    assert Rational(1, len(law)) == 1
conditional_cost = distance(evaluated[0][0], reference[0][0])
D = d + c*conditional_cost
assert D == 16 and D >= d
print('Theorem 5.3 (p. 6): d =', d, 'D =', D)

t = Symbol('t', positive=True)
objective = D*t + 2*kappa*(t*log(t)-t+1)
slope = diff(objective, t)
assert diff(slope, t).is_positive
mass, = solve(slope, t)
W = simplify(objective.subs(t, mass))
assert 0 < mass < 1 and mass == exp(-4)
assert W == 4*(1-mass) and W < objective.limit(t, 0, dir='+')
print('(5), (35) p. 18:', slope, 'mass =', mass, 'W =', W)
violations = [(x, z) for (x, y), (z, w) in product(evaluated, reference)
              if abs(y-w) > er*distance(x, z)]
assert not violations and mass*len(violations) <= delta
print('(10) violations:', violations)
train, ref = [loss(y, f(x)) for x, y in zip(points, labels)]
rhs = train + k*eps*W + 2*k*M*delta
assert ref == 1 and train == 0 and rhs == (1-mass)/2 and ref > rhs
print(f'(11): {ref} > {float(rhs):.6f}, shortfall {float(ref-rhs):.6f}')
integral = mass*(ref-train)
assert integral == exp(-4) and integral != ref-train
print('(25) p. 17:', ref-train, '!=', integral)
# Repaired bound: each marginal of the plan has mass 1-W/(2 kappa) and l1 distance 1-mass from its law.
assert simplify(mass - (1-W/(2*kappa))) == 0 and mass <= 1
kl = mass*log(mass)-mass+1
total = 2*(1-mass)
assert 1-mass <= sqrt(2*kl) and 2*kappa*kl <= W and total <= 2*sqrt(W/kappa)
assert integral <= k*(eps+er)*W + 2*k*M*delta
assert ref-train-integral <= Rational(3, 2)*k*M*total
repaired = train + k*(eps+er)*W + 2*k*M*delta + 3*k*M*sqrt(W/kappa)
assert ref <= repaired
print(f'Repair, (34), steps (26) to (41) and the square-root term: {ref} <= {float(repaired):.6f}')
print('OK')
