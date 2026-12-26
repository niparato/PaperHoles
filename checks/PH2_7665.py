from sympy import Matrix, Rational, integrate, simplify, solve, symbols
from itertools import product

u, v, s, t = symbols('u v s t', positive=True)
X = Matrix([u, 1-u+v])
Y = Matrix([2-u, 1-u+v])


def bounds(f):
    # Affine functions attain their extrema at corners.
    assert f.as_poly(u, v).total_degree() <= 1
    values = [f.subs({u: a, v: b}) for a, b in product((0, 1), repeat=2)]
    return min(values), max(values)


def kr(z):
    assert abs(z.jacobian([u, v]).det()) == 1
    for f in z:
        lo, hi = bounds(f)
        assert 0 <= lo <= hi <= 2
    # First coordinate is affine in U alone; invert it at rank s.
    assert not z[0].has(v)
    lo, hi = bounds(z[0])
    first = lo + (hi-lo)*s
    given_u, = solve(z[0]-first, u)
    second = z[1].subs(u, given_u)
    assert second.diff(v) == 1
    return Matrix([first, second.subs(v, t)])


assert all(bounds(f)[0] >= 0 for f in Y-X)
qx, qy = kr(X), kr(Y)
assert qx == Matrix([s, 1-s+t]) and qy == Matrix([1+s, s+t])
print('Definition 3.4:', qx.T, qy.T)


def rank(width, p):
    height = 1/width
    assert 0 < width <= 1 and height >= 0  # drops to zero after width
    assert integrate(height, (p, 0, width)) == 1
    return p/height


def mean(f):
    return integrate(f, (u, 0, 1), (v, 0, 1))


half = Rational(1, 2)
ranks = {s: rank(half, u), t: rank(Rational(1), v)}
assert [mean(r) for r in ranks.values()] == [half/2, half]
rx, ry = [-mean(q[1].subs(ranks)) for q in (qx, qy)]
assert ry > rx and ry-rx == half
print('Theorem 4.2, Definition 4.1:', ranks, rx, ry, ry-rx)

original = X[0]+Y[0]
common = qx[0]+qy[0]
assert original == 2 and common == 1+2*s and common != original
gap = qx[1]-qy[1]
assert gap == 1-2*s
print('Definition 4.3:', original, common, gap)

alpha = Rational(1, 4)
assert 0 < alpha <= 1
# Integrate the two branches of the simplex map on the unit square.
def simplex_mean(f):
    result = 0
    for a, b in [(u, v), (v, u)]:  # a is the larger input
        scale = alpha*a/(u+v)
        image = {s: scale*u, t: scale*v}
        assert all(r.is_positive for r in image.values())
        assert simplify(sum(image.values())-alpha*a) == 0
        result += integrate(f.subs(image), (b, 0, a), (a, 0, 1))
    return simplify(result)


x = symbols('x', positive=True)
cdf = integrate(1, (u, 0, x), (v, 0, x))  # both inputs at most x
assert cdf == x**2
m = integrate(x*cdf.diff(x), (x, 0, 1))
assert m == Rational(2, 3)
assert simplex_mean(s) == simplex_mean(t) == alpha*m/2 == Rational(1, 12)
sx, sy = [-simplex_mean(q[1]) for q in (qx, qy)]
assert (sx, sy, sy-sx) == (-1, -Rational(1, 6), Rational(5, 6))
assert gap.diff(s) < 0 and sy-sx >= gap.subs(s, alpha) == half
print('Corollary 4.5:', m, alpha*m/2, sx, sy, sy-sx)
assert all(-mean(q[1].subs({s: u, t: v})) == -mean(z[1]) for q, z in [(qx, X), (qy, Y)])
print('OK')
