import sympy as sp

x, c, a, t = sp.symbols('x c a t', real=True)
v = sp.Function('v')(x)
g = sp.Function('g')


def N(u):
    return sp.diff(u, x)**2 - 1


def loss(u):
    return sp.integrate(N(u)**2, (x, 0, 1))


def softplus(z):
    return sp.log(1 + sp.exp(z))


print('Theorem 4.1 (p. 3); Appendix A.1 (23), p. 13; Proposition A.2(b), p. 14')
slopes = sp.solve(N(a*x + c), a)
assert slopes == [-1, 1]
images = []
for s in slopes:
    u = s*x + c
    assert N(u) == loss(u) == 0
    assert sp.diff(u, c) == 1
    image = sp.integrate(sp.diff(u, x), (x, 0, 1))
    assert not image.has(c)
    images.append(image)
    linear = sp.diff(N(u + t*v), t).subs(t, 0)
    assert linear == 2*s*sp.diff(v, x)
    assert linear.subs(v, c).doit() == 0
    R = sp.Integral(g(t), (t, 0, x))/(2*s)
    assert sp.simplify(R.subs(x, 0).doit()) == 0
    assert linear.subs(v, R).doit() == g(x)
    weights = sp.Matrix([s, -s, c])
    net = weights.dot(sp.Matrix([softplus(x), softplus(-x), 1]))
    assert sp.simplify(sp.diff(net - u, x)) == 0
    assert (net - u).subs(x, 0) == 0
    assert weights.diff(c).norm() == 1
    print('branch:', u, 'loss:', loss(u), 'DN v:', linear, 'image:', image)

# Continuity of u' forces a single slope on the interval.
assert len(set(images)) == 2 and set(images) == set(slopes)
assert 0 not in images and min(images) < 0 < max(images)
print('components:', len(images), 'image gap:', max(images) - min(images))
print('OK')
