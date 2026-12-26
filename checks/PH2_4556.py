from sympy import Matrix, Poly, Rational as Q, exp, factorial2, simplify, sqrt, symbols

x, y, z, a, b, r = symbols('x y z a b r', real=True)
X = Matrix([x, y])
e = Matrix([1, 0])
R, h, delta = Q(1, 100), Q(1, 1000), Q(1, 100)
s = sqrt(1-h**2)
u = Matrix([-s, h])
assert e.dot(e) == u.dot(u) == 1 and (u+e).norm() < R
assert 0 < delta < 1-delta
print('Theorem 4.3 p. 8; R, h, delta, success:', *map(float, (R, h, delta, 1-delta)))

# Student t_n = standard normal divided by sqrt(chi-square_n/n).
n = 8
scale = sqrt(Q(n-2, n))
assert n > 4
variance = scale**2*n/(n-2)
fourth = scale**4*3*n**2/((n-2)*(n-4))
assert variance == 1 and fourth == Q(9, 2)
print('noise scale, variance, fourth:', scale, variance, fourth)


def E(p):
    return sum(c*factorial2(i-1)*factorial2(j-1)
               for (i, j), c in Poly(p, x, y).terms() if not (i%2 or j%2))


f = z**2 + sqrt(8)*z
fp, fpp = f.diff(z), f.diff(z, 2)
D = fp.subs(z, x)
esc = E(D**2 + f.subs(z, x)*fpp)
H = (D**2*X*X.T).applyfunc(E)
mu, mu1 = sorted(H.eigenvals())
gamma, alpha = mu/2, mu/2+mu1
eta = 2/(alpha+gamma)
assert esc > 0 and 0 < mu < mu1 and eta == Q(1, 16)
print('ESC, mu, mu1, gamma, alpha, sum, eta:', esc, mu, mu1, gamma, alpha, alpha+gamma, eta)


def envelope(k):
    moment = Poly(E(fp.subs(z, r*x)**k), r)
    assert all(c >= 0 for c in moment.all_coeffs())
    return moment.eval(1+R)


M1, M2 = envelope(4)**Q(1, 4), abs(fpp)
phi1, phi2 = envelope(16)**Q(1, 4), M1**2
radius_test = 6*sqrt(15)*M1*M2*R
cap = min(gamma**2/phi1, gamma**2*R**2/(variance*phi2))
assert R > 0 and radius_test < mu and 0 < cap < Q(1, 2)
print('orders 4, 16 at', float(1+R), 'M1, M2, phi1, phi2:', float(M1), M2, float(phi1), float(phi2))
print(f'6 sqrt(15) M1 M2 R = {float(radius_test):.5f}; epsilon cap {float(cap)}')

# Integrate out the independent centered noise first.
q = a*x+b*y
residual = f.subs(z, q)-f.subs(z, x)
deriv = fp.subs(z, q)
g = (residual*deriv*X).applyfunc(E)
unit_g = g.subs(b**3, b*(1-a**2)).subs(b**2, 1-a**2).applyfunc(simplify)
assert unit_g == 12*Matrix([a, b])-(4*a+8)*e
at_u = {a: -s, b: h}
g0 = g.subs(at_u).applyfunc(simplify)
second = ((residual**2+variance)*deriv**2*X.dot(X)).subs(at_u)
trace = simplify(E(second)-g0.dot(g0))
assert trace.is_finite and trace > 0
print('Lemma 2.2 covariance trace:', trace)
v = (u-eta*g0).applyfunc(simplify)
assert v == Matrix([(1-s)/2, h/4]) and v.norm() > 0
err = min((v/v.norm()-sign*e).norm() for sign in [-1, 1])
bound = 2*R*exp(-gamma/(alpha+gamma))
assert err > 1 > bound
print(f'error {float(err):.6f}; bound {float(bound):.7f}; gap {float(err-bound):.6f}')
neg_g = g.subs({a: -1, b: 0})
assert neg_g == -16*e and (v+e).norm() > 1 > R
print('pp. 24, 25; gradient at -e1:', neg_g, 'negative version of (21):', float((v+e).norm()), '>', float(R))
print('OK')
