# Theorem 4.1 (p. 4), equation (17), for scalar Brownian motion, x0 = y = 0, T = 1, grid 0 < 1/2 < 1.
from sympy import Matrix, Rational, diff, exp, integrate, limit, log, oo, pi, simplify, sqrt, symbols, together

x, z, c, m, B, D = symbols('x z c m B D', real=True)
t, h, e, r, u, d, a = symbols('t h e r u d a', positive=True)
half = Rational(1, 2)


def density(z, h):
    return exp(-z**2/(2*h))/sqrt(2*pi*h)


# Setting: f = 0, sigma = 1. The adjoint (6)-(7) has drift 0, diffusion 1 and rate 0.
f, sigma = 0, 1
assert diff(sigma**2, x) - f == 0 and diff(sigma**2, x, 2)/2 - diff(f, x) == 0
p = density(z - x, h)                                 # p(t,x;u,z) with h = u - t
assert integrate(density(z, h), (z, -oo, oo)) == 1
assert simplify(diff(p, h) - diff(p, z, 2)/2) == 0
target = simplify(diff(log(p), x))                    # (16c): gradient of log p(t,x;t_l,z)
assert simplify(target - (z - x)/h) == 0
bridge = target.subs({z: 0, h: 1 - t})                # bridge score in (3)
assert simplify(bridge + x/(1 - t)) == 0

# Left side of (17): the process (15) with s_c = bridge + c.
path = (1 - t)*(c*log(1/(1 - t)) + m)                 # m stands for the integral of dW_u/(1-u)
assert simplify(diff(path, t) - (bridge.subs(x, path) + c)) == 0
assert diff(path, m)/(1 - t) == 1
var = simplify(r**2*integrate(1/u**2, (u, r, 1)))     # r = 1 - t
mean = r*c*log(1/r)
assert simplify(var - r*(1 - r)) == 0
assert limit(mean.subs(c, 1), r, 0, '+') == 0 and limit(var, r, 0, '+') == 0
shift, v = simplify(mean.subs({c: 1, r: half})), var.subs(r, half)
kl_bound = simplify(shift**2/(2*v))
assert v == Rational(1, 4) and simplify(shift - log(2)/2) == 0 and simplify(kl_bound - log(2)**2/2) == 0
print('(15), (17): variance at t = 1/2:', v, ' mean shift:', shift, ' KL bound:', kl_bound, '=', kl_bound.evalf(6))

# Right side of (17), interior grid point a, t < a: A = Y(1-a) given B = Y(1-t) and D = Y(1).
# The covariances are those of Brownian motion, Cov(Y(p),Y(q)) = min(p,q).
S = Matrix([[1 - t, 1 - t], [1 - t, 1]])
g = Matrix([[1 - a, 1 - a]])
w = simplify(g*S.inv())
mean_target = simplify((w[0]*B + w[1]*D - B)/(a - t))
var_target = simplify(((1 - a) - (g*S.inv()*g.T)[0])/(a - t)**2)
assert simplify(mean_target - bridge.subs(x, B)) == 0
formula = 1/(a - t) - 1/(1 - t)
assert simplify(var_target - formula) == 0
primitive = log(1 - t) - log(a - t)
assert simplify(diff(primitive, t) - var_target) == 0
assert limit(log(1 - a + d) - log(d), d, 0, '+') == oo      # the primitive at t = a - d, for every a < 1
part = primitive.subs({a: half, t: half - d}) - primitive.subs({a: half, t: 0})
diverges = limit(part, d, 0, '+')
assert diverges == oo
kernel = density(z, e**2)                             # K_eps(z,0)
mass = simplify(integrate(kernel*density(z, 1), (z, -oo, oo))/density(0, 1))
assert integrate(kernel, (z, -oo, oo)) == 1 and simplify(mass - 1/sqrt(1 + e**2)) == 0
assert limit(mass, e, 0, '+') == 1 and limit(density(d, e**2), e, 0, '+') == 0
print('(16a)-(16c), (34): conditional variance of the target:', formula.subs(a, half))
print('integral over [0,1/2):', diverges, ' hence L(s,0) =', diverges, 'for every s')
print('(41), (42), p. 13: the constant is', -diverges, 'and the remaining term is', diverges)

# One interval: the target is the bridge score, and the limit outside gives c^2 = 2 KL.
one = integrate(simplify((bridge + c - bridge)**2), (t, 0, 1))*limit(mass, e, 0, '+')
assert one == c**2
print('one interval: L(s_c,0) =', one)

# Repair: weight t_l - t. By (37)-(38) the bridge score is the conditional mean of the target.
constant = integrate(together(simplify((half - t)*var_target.subs(a, half))), (t, 0, half))
weighted = integrate((half - t)*c**2, (t, 0, half)) + integrate((1 - t)*c**2, (t, half, 1)) + constant
assert simplify(weighted - c**2/4 - log(2)/2) == 0
print('(16b), (37)-(38) with weight: L_w(s_c,0) =', simplify(weighted))
step, l = symbols('step l', positive=True)
print('(21a): equal steps, weight at the left endpoints:', simplify(l*step - (l - 1)*step))
print('OK')
