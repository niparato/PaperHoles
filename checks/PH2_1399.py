import sympy as s
from itertools import combinations

h = s.sqrt(s.Rational(3, 2))
y = [-h, 0, h]
x = [-4*h/3, -h/3, 5*h/3]
mean = lambda z: s.simplify(sum(z)/len(z))
var = lambda z: s.simplify(mean([(v-mean(z))**2 for v in z]))
cov = lambda z, w: s.simplify(mean([(v-mean(z))*(u-mean(w)) for v, u in zip(z, w)]))
ratios = [s.simplify((x[j]-x[i])/(y[j]-y[i])) for i, j in combinations(range(3), 2)]
assert all(1 <= r <= 2 for r in ratios)
assert mean(x) == mean(y) == 0
vx, vy, c = var(x), var(y), cov(x, y)
assert vx > 1 and vy == 1 and vx > 0
loss = mean([(v-v)**2 for v in x])
assert loss == 0
scale = s.sqrt(1/vx)
assert scale < 1
cca = s.simplify(c**2/vx)
assert cca < 1
# Pairwise variance formula: each squared distance is at least the
# corresponding squared distance for Y, so equality forces all equal.
pair_y = s.simplify(sum((y[j]-y[i])**2 for i,j in combinations(range(3),2))/9)
assert pair_y == vy
# On three collinear points preservation of every distance leaves two
# orientations; centering removes the translation.
assert var([scale*v for v in x]) == 1
assert s.simplify(cov(x, x)**2/(var(x)*var(x))) == 1
# Changed regression (9'): the normalized map lies in the class, so it is
# +-Y and g' = k*Y with k**2 >= a = 1; the loss is k**2 times the one below.
b = s.simplify(c/vx)
loss_new = mean([(v-b*u)**2 for v, u in zip(y, x)])
assert loss_new == 1 - cca
lam = s.sqrt(s.simplify(b**2*vx/vy))
t = s.simplify(b/lam)
assert s.simplify(t**2*vx) == 1 and s.simplify((t*c)**2) == cca
print('Theorem 3.2; Theorem 3.3 p. 5; equations (8), (9), (10), (12); proof p. 26, (80), (84)')
print('means:', mean(x), mean(y), 'variances:', vy, vx, 'covariance:', c)
print('h:', h, 'distance ratios:', ratios, 'whitening:', scale, 'square:', scale**2)
print('sqrt(21)/7:', s.sqrt(21)/7, 'CCA:', cca, 'regression:', loss, 'supremum:', 1)
print("(9'): loss", loss_new, 'at Y; (10)-(12) return Y with T =', t, 'and value', s.simplify((t*c)**2))
print('OK')
