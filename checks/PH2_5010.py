from sympy import Matrix, Poly, diff, exp, simplify, symbols
from sympy.stats import E, Normal, characteristic_function

x = symbols('x', positive=True)
u, v, w, s = symbols('u v w s', real=True)
b = 1 + x**2
F = Matrix([1, x])
Fhat = Matrix([b, b*(1+x)])
family = [Poly(f, x) for f in (*F, *Fhat)]
degrees = [f.degree() for f in family]
assert degrees == list(range(4))
assert set(degrees[:2]).isdisjoint(degrees[2:])
print('Polynomial degrees:', degrees)

g, ghat = w, w/b
for link, inverse in [(g, w), (ghat, b*w)]:
    assert link.subs(w, 0) == 0
    for f, h in [(link, inverse), (inverse, link)]:
        assert simplify(f.subs(w, h) - w) == 0
        assert diff(f, w).is_positive and diff(f, w, 2) == 0

noise = Normal('noise', 0, 1)
phi = characteristic_function(noise)(s)
assert E(noise) == 0 and phi == exp(-s**2/2) and phi.is_positive
print('Noise mean and characteristic function:', E(noise), phi)

zhat = Matrix([u, v])
z = Matrix([u+v, v])
mean = g.subs(w, F.dot(z))
mean_hat = ghat.subs(w, Fhat.dot(zhat))
assert simplify(mean - mean_hat) == 0 and simplify(mean - u - (1+x)*v) == 0
print('Common mean:', mean.expand())

points = [(1, 1), (1, 2)]
H, Z = [Matrix.hstack(*(vec.subs({u: a, v: c}) for a, c in points))
        for vec in (zhat, z)]
assert all(entry != 0 for entry in (*H, *Z))
assert H.det() == 1
A = Z * H.inv()
assert A == z.jacobian(zhat) and A.det() != 0
assert sum(entry != 0 for entry in A.row(0)) == 2
print('Latent columns:', H, Z, 'determinant:', H.det(), 'map:', A)

# Here g is its own inverse.
h = g.subs(w, ghat)
slope = diff(h, w)
assert diff(slope, w) == 0 and diff(slope, x).is_negative
lhs = diff(F.dot(z), u)
required = simplify(lhs / Fhat[0])
assert lhs == 1 and required == slope and diff(required, x).is_negative
print('Appendix A.2, p. 21, (30)-(32):', f'{lhs} = c0 * ({Fhat[0]}); required c0:', required)
print('OK')
