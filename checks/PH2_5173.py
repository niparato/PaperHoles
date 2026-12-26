from itertools import product
import sympy as s

X = (0, 1)
grid = initial = X
q = 1
tau2 = 1
eps, delta = s.Rational(1, 20), s.Rational(1, 4)
assert eps >= 0 and 0 < delta < 1 and tau2 > 0
assert set(grid) == set(X) and all(initial.count(x) == 1 for x in X)
L2 = 2*s.log(2/delta)
n = s.Symbol('n', positive=True, integer=True)
b = n*(n+1)
a = s.sqrt(2*s.log(b*len(grid)/delta))
assert s.summation(1/b, (n, 1, s.oo)) == 1 and a.is_positive
print('Theorem 3.4, Assumptions 3.1, 3.2, Lemma 3.3, pp. 13, 14')
print('epsilon, delta, L^2, a_n:', eps, delta, L2, a)


def kernel(x, y):
    return s.exp(-s.Rational(1, 2)*(x-y)**2)


K = s.Matrix([[kernel(x, y) for y in X] for x in X])
rho = K[0, 1]
assert K.is_positive_definite and 0 < rho < 1
u, v = s.symbols('u v', real=True)
assert s.diff(kernel(u, v), u, 2, v, 2).subs(v, u) == 3
for i, j in product(X, repeat=2):
    variance = K[i, i]+K[j, j]-2*K[i, j]
    distance = abs(i-j)
    assert 0 <= variance <= distance**2
    tail = s.erfc(distance*s.sqrt(L2/(2*variance))) if variance else s.S.Zero
    assert tail.evalf() <= s.exp(-L2/2) == delta/2

# Exhaust all signs of the two objective differences, including ties.
scores = [min(abs(x-y) for y in initial) for x in X]
assert scores == [0, 0]
for signs in product((-1, 0, 1), repeat=2):
    values = [(0, 0), signs]
    def dominates(x, y):
        return values[x] != values[y] and all(i >= j for i, j in zip(values[x], values[y]))
    front = [x for x in X if not any(dominates(y, x) for y in X)]
    chosen = sorted(front, key=lambda x: (-scores[x], x))[:q]
    assert len(chosen) == q and chosen[0] in initial
    assert chosen == [int(min(signs) >= 0 and max(signs) > 0)]

# Order the points a,b. The observation sums are counts times sample means.
r = s.Symbol('r', positive=True)
m = s.Symbol('m', positive=True, integer=True)
prior = s.Matrix([[1, r], [r, 1]])
assert prior.subs(r, rho) == K
counts = s.diag(n, m)
cov = (prior.inv()+counts/tau2).inv().applyfunc(s.cancel)
mean = cov*counts*s.Matrix([u, v])/tau2
d = s.Matrix([-1, 1])
residual = s.factor(s.limit((d.T*cov*d)[0], n, s.oo))
assert s.simplify(residual-1/(1/(1-r**2)+m)) == 0
assert (1/(1/(1-rho**2)+m)).is_positive
limit_mean = s.limit((d.T*mean)[0], n, s.oo)
assert s.simplify(limit_mean+u-(r*u+m*(1-r**2)*v)/(1+m*(1-r**2))) == 0
print('one-sided limits (r = rho, m = n_b):', residual, limit_mean)
# Set inverse counts to zero jointly after cancellation.
for expr in [*cov, *(mean-s.Matrix([u, v]))]:
    expr = s.cancel(expr.subs({n: 1/n, m: 1/m}))
    assert expr.subs({n: 0, m: 0}) == 0

V = (d.T*K*d)[0]
assert V == 2*(1-rho)
p = s.erfc(2*eps/s.sqrt(2*V))/2
prob_E = 2*p**2
upper = 1-prob_E
threshold = 1-delta
mean_success = 1  # joint limits above and the strong law
assert upper.evalf(30) < threshold < mean_success
print('margin, V:', 2*eps, V)
print('P(E), draw success upper bound, gap to threshold:',
      *(format(float(t), '.5f') for t in (prob_E, upper, threshold-upper)))
print('threshold, mean success:', threshold, mean_success)
print('OK')
