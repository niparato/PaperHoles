from itertools import product
from sympy import (Matrix, Rational, diff, exp, expand, eye, factorial, hermite_prob,
                   limit, log, oo, simplify, sqrt, symbols, zeros)

print('Assumptions 2.1, 2.2; Theorems 3.1, 3.3; (14) p. 28, (16) p. 29')
print('Scaled output in (22), (27), (37), bounds (36), (40), pp. 29-31')
z = symbols('z')
sigma = z
lam = C = w = 1
assert all(abs(diff(sigma, z, k)) <= lam for k in range(1, 4))
# Orthogonality gives the entire expansion once the polynomial identity holds.
c0 = sigma.subs(z, 0)
c1 = sigma.coeff(z, 1)
assert sigma == c0 + c1 * hermite_prob(1, z) and c0 == 0 and c1 > 0
assert w > 0 and c1**2 * factorial(1) <= C * 1**(-Rational(3, 2)-w)

# Exact finite support and projection moments for each class.
n = d = N = 4
m = n // 2
y = Matrix([1]*m + [-1]*m)
assert 2*m == n and d/n == N/n == 1 and sum(y) == 0
v = Matrix(symbols('v:4', real=True))
r = v.dot(v)
for label in (1, -1):
    rows = [Matrix((label,) + signs) for signs in product((-1, 1), repeat=d-1)]
    mean = sum(rows, zeros(d, 1)) / len(rows)
    assert mean == label * eye(d)[:, 0]
    # Hoeffding proxy: sum of squared half-ranges of independent summands.
    proxy = sum(((max(col)-min(col))/2)**2 * t**2 for col, t in zip(zip(*rows), v))
    assert expand(r - proxy) == v[0]**2
    q = [row.dot(v)**2 for row in rows]
    assert expand(sum(q)/len(q)) == r
    variance = sum((x-r)**2 for x in q)/len(q)
    assert expand(2*r**2 - variance) == 2*sum(t**4 for t in v)

# Differentiate (1) at a finite realization with unit columns; the weights a
# are symbolic. The asymptotic calculation below averages over random columns.
X = Matrix.hstack(y, *[Matrix(s) for s in [(1,-1,1,-1), (1,1,1,-1), (-1,1,1,1)]])
T = Matrix.hstack(y, *[Matrix(s) for s in [(-1,1,1,-1), (1,-1,-1,-1), (1,1,-1,1)]])
assert all(M[:, 0] == y and all(abs(t) == 1 for t in M) for M in (X,T))
W = Matrix(d, N, symbols('w:16'))
W0 = eye(d)
W0[:, 0] = Matrix([1,1,1,1])/2
assert all(col.dot(col) == 1 for col in W0.columnspace()) and W0.rank() == N
a = Matrix(symbols('a:4'))
e = y - (X*W).applyfunc(lambda t: sigma.subs(z, t))*a
loss = e.dot(e)/(2*n)
G = -loss.diff(W).subs(dict(zip(W, W0)))
b = W0*a
S = X.T*X/n
beta = X.T*y/n
A = c1*beta*a.T
B = (diff(sigma,z)-c1)*beta*a.T
output = -X.T*(X*W0*a)*a.T/n
assert B.is_zero_matrix and (G-A-B-output).expand().is_zero_matrix
assert (output+S*b*a.T).expand().is_zero_matrix and output != zeros(d,N)
assert (G-X.T*(y-X*b)*a.T/n).expand().is_zero_matrix
F = T*(W0+G)
initial = c1*T*W0
spike = c1*c1*T*beta*a.T
Delta = (F-initial-spike).expand()
assert (Delta+T*S*b*a.T).expand().is_zero_matrix and Delta != zeros(n,N)

# Differentiate the modified loss with an extra output normalization.
scaled_e = y - X*W*a/sqrt(N)
scaled_loss = scaled_e.dot(scaled_e)/(2*n)
scaled_G = -scaled_loss.diff(W).subs(dict(zip(W, W0)))
assert (scaled_G - A/sqrt(N) + S*b*a.T/N).expand().is_zero_matrix
assert (T*scaled_G - spike/sqrt(N) - Delta/N).expand().is_zero_matrix
# With step sqrt(N) the update is A - S*b*a^T/sqrt(N): same spike, error divided by sqrt(N).
update = sqrt(N)*scaled_G
assert (update - A + S*b*a.T/sqrt(N)).expand().is_zero_matrix
assert (T*(W0+update) - initial - spike - Delta/sqrt(N)).expand().is_zero_matrix

# General n: conditional Gaussian quadratic forms with covariance I/n.
n, kappa = symbols('n kappa', positive=True)
mean_a = mean_b = n*(1/n)  # trace(I)/n and trace(W0.T W0)/n
var_a = n*(3/n**2 - (1/n)**2)
# A uniform unit column has n exchangeable squared coordinates summing to 1.
offdiag_second = 1/n
gram_sq = n + n*(n-1)*offdiag_second
var_b = simplify(2*gram_sq/n**2)
assert mean_a == mean_b == 1 and simplify(var_b-2*(2*n-1)/n**2) == 0
print('Squared norms: means', mean_a, mean_b, 'variances', var_a, var_b)
# Simultaneously bound both squared norms and both projection ratios below
# by 1-eps, using conditional Chebyshev for the two independent data draws.
eps = n**(-Rational(1,4))
failure = (var_a + var_b + 2*(2/n))/eps**2
prob_lower = 1-failure
grad_lower = sqrt(1-eps)*sqrt(1-eps)*(1-eps)
feature_lower = grad_lower*sqrt(1-eps)
threshold = kappa*log(n)**2/n
p = limit(prob_lower, n, oo)
g = limit(grad_lower, n, oo)
f = limit(feature_lower, n, oo)
t = limit(threshold, n, oo)
assert p == 1 and g > t and f > 0
print('Gradient and normalized feature lower limits:', g, f, 'threshold:', t)
# Bounds (36) and (40) without their constants, at d = N = n, multiplied by sqrt(N).
dd = NN = n
b36 = (sqrt(n)+sqrt(dd))*(sqrt(n)+sqrt(NN))*log(NN)/(n*sqrt(NN*dd))
b40 = (2*sqrt(dd)+sqrt(n))*log(n)*log(NN)/(sqrt(n)*NN)
rate = log(n)**2/sqrt(n)
ratios = [simplify(sqrt(NN)*q/rate) for q in (b36, b40)]
assert [limit(q, n, oo) for q in ratios] == [0, 3]
print('sqrt(N) times (36) and (40), over log(n)**2/sqrt(n):', *ratios)
# Equation (16), with u = log(n) for the second exponential.
c, u = symbols('c u', positive=True)
rhs = kappa*(limit(n*exp(-c*n), n, oo) + limit(exp(u-c*u**2), u, oo))
assert rhs == 0 and p > rhs
print('(16) exceedance probability tends to', p, 'rather than', rhs)
print('OK')
