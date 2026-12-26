from itertools import product
from sympy import Matrix, Rational, diff, exp, log, simplify, sqrt, symbols

n = d = 4
indices = range(1, n + 1)
intervals = [(3*i, 3*i + 1) for i in indices]
assert d >= n and all(a < b for a, b in intervals)
assert all(b < c for (_, b), (c, _) in zip(intervals, intervals[1:]))
pos = [(i, i) for i in indices]
neg = [(i, j) for i, j in product(indices, repeat=2) if i != j]
for pairs in (pos, neg):
    for side in zip(*pairs):
        assert all(Rational(side.count(i), len(side)) == Rational(1, n) for i in indices)
print('Theorem 5.3, Example 5.4, Definition 3.2:', intervals, len(pos), len(neg))

x = symbols('x', real=True)
t, b = 3*log(2), 0
c1, c2 = 1, 0
phi = -log(1 + exp(-t*x + b))
psi = (n-1)*log(1 + exp(t*x - b))
assert t > 0 and (c1, c2) == (1, 0)
for g, sign, weight in [(phi, -1, 1), (psi, 1, n-1)]:
    r = exp(sign*(t*x-b))
    first = weight*t*r/(1+r)
    curvature = weight*t**2*r/(1+r)**2
    assert first.is_positive and curvature.is_positive
    assert simplify(diff(g, x)-first) == 0
    assert simplify(sign*diff(g, x, 2)-curvature) == 0
threshold = Rational(-1, n-1)
a = Rational(n-2, 2*(n-1))
p = diff(phi, x).subs(x, 1)
q = diff(psi, x).subs(x, threshold)
assert simplify(p/t) == Rational(1, 9) and simplify(q/t) == 1
assert p < a*q
ratio = (1+exp(t/(n-1)+b))/(1+exp(t-b))
assert ratio == Rational(1, 3) < Rational(n-2, 2)
print('derivatives in units of t:', p/t, q/t, 'bound:', a*q/t, '(10):', ratio, Rational(n-2, 2))

w = {i: Matrix([4*int(i == j)-1 for j in indices])/sqrt(12) for i in indices}
P, N = [[w[i].dot(w[j]) for i, j in pairs] for pairs in (pos, neg)]
assert all(len(v) == d and v.dot(v) == 1 for v in w.values())
assert set(P) == {1} and set(N) == {threshold}
mu_sum = sum(w.values(), Matrix.zeros(d, 1))
assert mu_sum.is_zero_matrix
assert sum(N) == mu_sum.dot(mu_sum) - sum(P)
assert sum(N)/len(N) == Rational(-n, len(neg))
assert not any(s < 1 for s in P) and not any(s < threshold for s in N)
print('simplex denominator squared:', 4**2 + d - 2*4, 'similarities:', P, N)
loss = (sum(log(1+exp(-t*s+b)) for s in P) + sum(log(1+exp(t*s-b)) for s in N))/n
bound = -phi.subs(x, 1) + psi.subs(x, threshold)
assert simplify(loss-bound) == 0
assert bound == log(Rational(9, 8)) + 3*log(Rational(3, 2))
print('loss and lower bound:', loss, bound)

z = a*x - Rational(n, 2*(n-1))
h = -phi + psi.subs(x, z)
slope = simplify(diff(h, x).subs(x, 1)/t)
assert z == (x-2)/3 and z.subs(x, 1) == threshold
assert slope == Rational(2, 9) > 0 and simplify(h.subs(x, 1)-loss) == 0
# At x = 1 - delta the required mean falls short by delta/3.
delta = symbols('delta', positive=True)
gap = simplify(sum(N)/len(N) - z.subs(x, 1-delta))
assert gap == delta/3 and gap.is_positive
print('Theorem C.10 p. 23: h prime at 1 in units of t:', slope, 'mean floor:', threshold, 'target:', z, 'gap:', gap)

# Repair: u_i, v_i = A*s_i +- C*e with A**2 = (1+x)/2, C**2 = (1-x)/2, s_i.s_j = -1/(k-1), e orthogonal to all s_i,
# for k instances. These vectors give equality in Lemma C.6.
k = symbols('k', positive=True)
A2, C2 = (1+x)/2, (1-x)/2
mean = ((k-2)*x - k)/(2*(k-1))
assert simplify(A2 - C2 - x) == 0 and simplify(-A2/(k-1) - C2 - mean) == 0
below = -(k-2)*(1-x)/(2*(k-1))
assert simplify(mean + 1/(k-1) - below) == 0
print('repair, k instances: P =', simplify(A2 - C2), ' N =', mean, ' N + 1/(k-1) =', below)
print('OK')
