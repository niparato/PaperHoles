import mpmath as m
import numpy as np

m.mp.dps = 30
pi = m.pi
print('Theorem 3, (4.2), p. 9; proof on p. 28, (A.6), (A.7), (A.8), (A.10)')

# 1. The ideal flow. X0 ~ N(1,1) and X1 ~ N(0,1) are independent of each other and of Z: Gaussian regression.
alpha = lambda s: m.cos(pi*s/2)
sigma = lambda s: m.sin(pi*s/2)
dalpha = lambda s: -pi*m.sin(pi*s/2)/2
dsigma = lambda s: pi*m.cos(pi*s/2)/2
assert m.almosteq(alpha(0), 1) and m.almosteq(sigma(0), 0)
assert m.almosteq(alpha(1), 0) and m.almosteq(sigma(1), 1)
s = m.mpf('0.5')
variance = alpha(s)**2 + sigma(s)**2
covariance = alpha(s)*dalpha(s) + sigma(s)*dsigma(s)
assert m.almosteq(variance, 1) and m.almosteq(covariance, 0)
v = dalpha(s)  # E[alpha' X0 + sigma' X1 | X_s = x] for every x; constant in z, so it minimizes L_lambda
assert m.almosteq(v, -pi/(2*m.sqrt(2)))
print('true minimizer =', m.nstr(v, 10))


# 2. The factor h(z) of (4.2): z' in [0,1], xi over the whole line, any lambda > 0.
def closed(z, b):
    return 1 - (m.exp(-b*z)*m.cos(b*z) + m.exp(-b*(1-z))*m.cos(b*(1-z)))/2


def direct(z, lam):
    # The real part of the integral over z' is below; the imaginary part is odd in xi. The tail is < 1/(6 lam top^4).
    def f(xi):
        inner = (m.sin(2*pi*xi*z) + m.sin(2*pi*xi*(1-z)))/(2*pi*xi) if xi else m.mpf(1)
        return inner/(1 + lam*xi**4)
    top = 50/m.root(lam, 4)
    return 2*m.quad(f, m.linspace(0, top, 201)), 1/(6*lam*top**4)


for lam in (m.mpf(1), (2*pi)**4, m.mpf('0.01')):  # (2 pi)^4 is lambda = 1 with the denominator 1 + |2 pi xi|^4
    b = m.sqrt(2)*pi/m.root(lam, 4)
    for z in (m.mpf(0), m.mpf('0.3'), m.mpf('0.5')):
        value, tail = direct(z, lam)
        assert abs(value - closed(z, b)) < tail + m.mpf(10)**-12
    assert closed(0, b) == (1 - m.exp(-b)*m.cos(b))/2 < 1
b = m.sqrt(2)*pi
for z, name in ((m.mpf(0), 'z = 0  '), (m.mpf('0.5'), 'z = 1/2')):
    h = closed(z, b)
    assert abs(h - 1) > 0.06
    print(name + ': h = %.4f, formula (4.2) gives %.4f' % (h, v*h))

# 3. Zero extension of the constant f = v: its fourth derivative acts on phi = z^4 as 24 f.
boundary = v*m.quad(lambda t: 24, [0, 1])
assert m.almosteq(boundary, 24*v) and boundary != 0
print('24f =', m.nstr(boundary, 10))

# 4. The repaired formula, for a law that depends on z: X0 | Z=z ~ N(cos(2 pi z), 1), s = 1/2, x = 1, lambda = 1e-4.
a, da, lam = np.cos(np.pi/4), -np.pi/2*np.sin(np.pi/4), 1e-4
mean = lambda t: np.cos(2*np.pi*t)
weight = lambda t: np.exp(-(1 - a*mean(t))**2/2)
t, wt = np.polynomial.legendre.leggauss(300)
t, wt = (t + 1)/2, wt/2
basis = [np.polynomial.legendre.Legendre.basis(j, domain=[0, 1]) for j in range(40)]
P = np.array([q(t) for q in basis])
P2 = np.array([q.deriv(2)(t) if j > 1 else 0*t for j, q in enumerate(basis)])
w = weight(t)*wt
R = np.linalg.inv(np.linalg.cholesky((P*w) @ P.T))
mu, Q = np.linalg.eigh(R @ ((P2*w) @ P2.T) @ R.T)
phi = (R.T @ Q).T @ P  # eigenfunctions, orthonormal for the weight
repaired = ((phi*w) @ (da*mean(t))/(1 + lam*mu)) @ phi
# Direct minimization of the discretized loss, without any boundary condition.
n = 1501
g = np.linspace(0, 1, n)
d = g[1]
D2 = (np.eye(n - 2, n) - 2*np.eye(n - 2, n, 1) + np.eye(n - 2, n, 2))/d**2
mass = weight(g)*d
mass[[0, -1]] /= 2
minimizer = np.linalg.solve(np.diag(mass) + lam*d*D2.T @ (weight(g)[1:-1, None]*D2), mass*da*mean(g))
error = np.max(np.abs(np.interp(t, g, minimizer) - repaired))
assert error < 1e-4 and np.max(np.abs(repaired - da*mean(t))) > 0.1
print('repaired formula against direct minimization: error %.0e' % error)
print('OK')
