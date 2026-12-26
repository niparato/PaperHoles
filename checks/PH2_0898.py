import itertools
import sympy as s

R = s.Rational
x, y, h, T = s.symbols('x y h T', real=True)
v = s.Matrix([x, y])
H1 = s.Matrix([[3, -2], [-2, 3]]) / 20
H2 = s.Matrix([[3, 2], [2, 3]]) / 20
a1 = s.Matrix([-R(1, 2), R(2, 5)])
a2 = s.Matrix([R(1, 2), R(2, 5)])
def loss(H, a):
    return s.expand(((v-a).T * H * (v-a))[0] / 2)
g1, g2 = loss(H1, a1), loss(H2, a2)
mean = s.expand((g1 + g2) / 2)
assert mean == R(3, 40)*(x*x+y*y)-R(11, 100)*y+R(203, 4000)
assert set(H1.eigenvals()) == {R(1, 20), R(1, 4)}
assert H1.eigenvals() == H2.eigenvals()
assert all(-1 < a[0] < 1 and -R(1, 2) < a[1] < R(1, 2) for a in (a1, a2))
vertices = list(itertools.product([-1, 1], [-R(1, 2), R(1, 2)]))
maximum = max(g.subs({x: xx, y: yy}) for g in (g1, g2) for xx, yy in vertices)
assert maximum == R(729, 2000) and maximum < 1
u = {x: 0, y: R(1, 2)}
assert s.diff(mean, x).subs(u) == 0 and s.diff(mean, y).subs(u) == -R(7, 200)
# Positive curvature and negative y derivative throughout the rectangle establish the minimizer.
assert s.diff(mean, y).subs(y, R(1, 2)) < 0
clip = s.expand(mean.subs({x: 0, y: R(1, 2)-h}) - mean.subs(u))
assert clip == R(7, 200)*h + R(3, 40)*h**2
sphere_extra = s.trace((H1+H2)/2)*h**2/4
assert sphere_extra == R(3, 40)*h**2
# A uniform sphere vector in dimension two has mean zero and covariance I/2.
grads = [tuple(s.diff(g, z).subs(u) for z in (x, y)) for g in (g1, g2)]
assert grads == [(R(13, 200), -R(7, 200)), (-R(13, 200), -R(7, 200))]
proof_bound = R(1, 4)*h**2/2
assert s.expand(clip-proof_bound-h*(7-10*h)/200) == 0
# For h in (0,1/2], the difference is positive.
assert 7-10*R(1, 2) > 0
assert s.simplify(R(7, 200)*s.sqrt(2)*T**(-R(1, 4))*T - R(7, 200)*s.sqrt(2)*T**R(3, 4)) == 0
assert s.sqrt(2)*64**(-R(1, 4)) == R(1, 2)
# The minimizer over R^2 of a balanced sum lies outside the domain.
free = s.solve([s.diff(mean, x), s.diff(mean, y)], [x, y], dict=True)[0]
assert free == {x: 0, y: R(11, 15)} and free[y] > R(1, 2)
# u + (h/r)(c-u) + h b = (1-h/r) u + (h/r)(c + r b): the shifted point is in the clipped domain.
uu, c, b, r = s.symbols('uu c b r', positive=True)
assert s.expand(uu + h/r*(c-uu) + h*b - ((1-h/r)*uu + h/r*(c+r*b))) == 0
# Corollary 1, strongly convex case: S = 1 gives B = T; P = 1 gives B = T^(2/3) because r d = 1.
t = s.symbols('T', positive=True)
def lower(B):
    return R(7, 200)*s.sqrt(2)*B**(-R(1, 4))*t
switching, path = lower(t), lower(t**R(2, 3))
assert s.limit(switching/(2*s.sqrt(t)+4)/t**R(1, 5), t, s.oo) == s.oo
assert s.limit(path/(2*t**R(2, 3)+4*t**R(1, 3))/t**R(1, 7), t, s.oo) == s.oo
# The convex bound (14), of order sqrt(2) T^(3/4), is above the lower bound.
assert s.simplify(switching/(s.sqrt(2)*t**R(3, 4))) == R(7, 200)
print('Theorem 1 (15), p. 7; equation (40), p. 28')
print('H1, H2:', H1, H2, 'a1, a2:', a1.T, a2.T)
print('eigenvalues 1/20, 1/4:', list(H1.eigenvals()))
print('domain diameter sqrt(5), radius 1/2; maximum:', maximum)
print('mean:', mean, 'minimum point (0, 1/2), gradient:', [s.diff(mean,z).subs(u) for z in (x,y)])
print('T >= 64, h = sqrt(2) T^(-1/4); clipping:', clip, 'sphere:', sphere_extra)
print('lower bound: 7 sqrt(2)/200 T^(3/4)')
print('gradients:', grads, 'proof bound:', proof_bound, 'difference:', s.factor(clip-proof_bound))
print('balanced sum, minimizer over R^2:', (free[x], free[y]), '(outside the domain)')
print('Corollary 1, S = 1: regret >=', switching, 'against 2 sqrt(T) + 4; P = 1: regret >=', s.simplify(path), 'against 2 T^(2/3) + 4 T^(1/3)')
print('bound (14) sqrt(2) T^(3/4): not contradicted')
print('OK')
