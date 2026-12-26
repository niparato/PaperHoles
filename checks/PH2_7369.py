from sympy import (Interval, Matrix, Rational, besseli, cos, diff, erf, exp, integrate,
                   log, oo, pi, simplify, sin, sqrt, symbols, trigsimp)
from sympy.calculus.util import function_range

s, w, v = symbols('s w v', real=True)
unit = Interval.open(0, 1)
latent = unit * unit
assert unit.is_open and latent.is_open
# Both factors are intervals, hence their product is convex.
x = Matrix([s, w])
positive = x.subs(w, v)
assert x.jacobian([s, w]).is_Identity
label = s >= Rational(1, 2)
assert positive[0] == x[0] and label.subs(s, positive[0]) == label


def avg(expr, t):
    return integrate(expr, (t, unit.start, unit.end))


rho = 1 / unit.measure
joint = rho**2
kernel = rho
assert joint > 0 and avg(avg(joint, w), s) == 1
assert kernel > 0 and avg(kernel, v) == 1
assert not joint.free_symbols and not kernel.free_symbols
f, h = x[1], x[0]
for output, t in [(f, w), (h, s)]:
    assert output.is_polynomial(s, w) and function_range(output, t, unit) == unit

# One positive and k negative sample positions, all with positive outputs.
a, b, c = symbols('a b c', positive=True)
k = symbols('k', integer=True, positive=True)
tau = 1


def score(other):
    cosine = a * other / (sqrt(a**2) * sqrt(other**2))
    return exp(cosine / tau)


loss = -log(score(b) / (k * score(c)))
assert score(b) == score(c) == exp(1) and simplify(loss - log(k)) == 0
conditional_mean = avg(f * joint, w) / avg(joint, w)
variance = avg((f - conditional_mean)**2 * joint, w) / avg(joint, w)
assert variance == Rational(1, 12) > 0
print('Theorem 3.1, Assumptions 3.1 and 3.2:', loss, 'conditional variance:', variance)


def eq14(output, t):
    density = avg(joint, w if t == s else s)
    entropy = -avg(density * log(density), t)
    distance = (output - output.subs(w, v))**2
    alignment = avg(avg(avg(distance * joint * kernel, v), w), s)
    assert entropy == 0
    return alignment - entropy


contrast_gap = simplify(loss.subs(a, f) - loss.subs(a, h))
fw, hs = eq14(f, w), eq14(h, s)
assert contrast_gap == 0 and fw == Rational(1, 6) and hs == 0
assert fw - hs != contrast_gap
print('Step 1, p. 13: contrastive gap', contrast_gap, 'Eq. (14):', fw, hs)

# Two invariant coordinates; v still denotes the resampled W.
u, q, r, theta = symbols('U V R theta', positive=True)
obs = Matrix([u, q, w])
pair = obs.subs(w, v)
assert (unit * unit * unit).is_open and obs.jacobian(obs).is_Identity
assert pair[:2] == obs[:2] and label.subs(s, pair[0]) == label.subs(s, u)
assert rho**3 > 0 and avg(avg(avg(rho**3, u), q), w) == 1
radius, angle = sqrt(-2*log(u)), 4*pi*q
period = 2*pi
shift = simplify(period / diff(angle, q))
assert shift == Rational(1, 2) and angle.subs(q, 1) / period == 2
angle_density = 2 / diff(angle, q)
u_inverse = exp(-r**2/2)
assert simplify(radius.subs(u, u_inverse)) == r
radial_density = -diff(u_inverse, r)
assert radial_density == r*exp(-r**2/2)
xy = Matrix([r*cos(theta), r*sin(theta)])
jac = trigsimp(xy.jacobian([r, theta]).det())
assert jac == r


def Phi(z):
    return (1 + erf(z/sqrt(2))) / 2


# The CDF Jacobian cancels the planar density, on both branches combined.
normal = diff(Phi(s), s)
assert normal.is_positive and Phi(s).limit(s, -oo) == 0
assert Phi(s).limit(s, oo) == 1
cdf_jac = normal.subs(s, xy[0]) * normal.subs(s, xy[1])
density = simplify(radial_density * angle_density / (jac*cdf_jac))
assert density == 1
out = xy.subs({r: radius, theta: angle}).applyfunc(Phi)
assert out.subs(w, v) == out and out.subs(q, q + shift).equals(out)
assert integrate(rho, (q, 0, 1-shift)) == Rational(1, 2)
alignment = (out - out.subs(w, v)).dot(out - out.subs(w, v))
entropy = -avg(avg(density*log(density), u), q)
assert alignment == entropy == 0
print('Step 4, p. 15: shift', shift, 'Eq. (14):', alignment - entropy)

# Each cosine reaches 1 only at zero difference in (-1,1).
features = Matrix([cos(period*u), sin(period*u), cos(period*q), sin(period*q)])
sim = cos(period*(u-a)) + cos(period*(q-b))
assert trigsimp(features.dot(features.subs({u: a, q: b})) - sim) == 0
for coord in (u, q):
    assert simplify(sim.subs(coord, coord+1) - sim) == 0
peak = sim.subs({a: u, b: q})
assert peak == 2 and simplify(sim.subs({a: u+shift, b: q})) < peak
# The unit-period integral of exp(cos(2*pi*x)) is I_0(1).
norm = besseli(0, 1)**2
A_uniform = norm / norm
energy, t = symbols('energy t', positive=True)
centered = energy - 2*t*(t*A_uniform) + t**2*A_uniform
assert simplify(centered - (energy-t**2)) == 0
assert simplify(a**-2 + b**-2 - 2/(a*b) - (a-b)**2/(a*b)**2) == 0
assert a**-2*a == 1/a
population = -peak + log(norm*A_uniform)
assert population == -2 + log(norm) and log(A_uniform) == 0
print('Population minimum:', population, population.evalf())
print('OK')
