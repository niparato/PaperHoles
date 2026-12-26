from sympy import Matrix, Rational, diff, expand, simplify, sqrt, symbols

x, n, z, w, y, u = symbols('x n z w y u', real=True)
# Independent unit normals in the order X, N, Z.
basis = Matrix([x, n, z])
Y, W = x + n, x + z
alpha = [1, Rational(1, 2)]
a, sigma = sqrt(alpha[1]), sqrt(1 - alpha[1])
xt = W / sqrt(2)
assert alpha[0] > alpha[1] > 0 and sigma > 0
assert Y.subs(n, 0) == x and diff(Y, n) == 1
assert simplify(xt - a*x - sigma*z) == 0
joint = Matrix([x, Y, xt]).jacobian(basis)
assert joint.det() != 0
cov = joint * joint.T
assert cov[1, 1] == 2
residual = Matrix([xt - a*x]).jacobian(basis)
assert residual * joint.T == Matrix([[0, 0, sigma**2]])

# Complete squares in twice the negative log density, ignoring constants.
q = x**2 + (y-x)**2
r = q + (w-x)**2

def posterior(poly):
    var = 2 / diff(poly, x, 2)
    mean = -diff(poly, x).subs(x, 0)*var/2
    assert var > 0 and not expand(poly - (x-mean)**2/var).has(x)
    return mean, var

m, v = posterior(q)
mu, var = posterior(r)
assert (m, v) == (y/2, Rational(1, 2))
assert mu == (w+y)/3 and var == Rational(1, 3)
error = x - mu.subs({w: W, y: Y})
mse = sum(diff(error, b)**2 for b in basis)
assert mse == var > 0  # Nondegenerate normal error has no atom at zero.

# Eq. (42), with the signal coefficient from Eq. (4).
def tweedie(mean, variance):
    score = diff(-(u-mean)**2/(2*variance), u)
    return simplify(((u + sigma**2*score)/a).subs(u, w/sqrt(2)))

observed = tweedie(a*m, a**2*v + sigma**2)
oracle = tweedie(a*x, sigma**2)
assert simplify(observed-mu) == 0 and oracle == x
assert simplify(oracle-observed-error.subs({n: y-x, z: w-x})) == 0
print('Theorem 3.1; pp. 14, 15, 16; Eq. (42)')
print('alpha, signal scale, noise variance:', alpha[1], a, sigma**2)
print('Y variance, X|Y:', cov[1, 1], m, v)
print('X|W,Y:', mu, var, 'MSE:', mse, 'exact recovery probability: 0')
print('Tweedie outputs:', observed, oracle)
print('OK')
