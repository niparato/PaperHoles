from sympy import I, Matrix, Rational, conjugate, cos, exp, limit, simplify, symbols
from sympy.calculus.util import continuous_domain
from sympy import S

x, y, a, b = symbols('x y a b', real=True)


def h(t):
    return 1 / (1 + (t - 1)**2)


def mean(f):
    return (f(1) + f(-1)) * Rational(1, 2)


assert continuous_domain(h(x), x, S.Reals) == S.Reals
assert h(x).is_positive and (1 / h(x) - 1).is_nonnegative
assert mean(lambda z: z) == 0 and mean(lambda z: z**2) == 1
k = h(x) * h(y)
assert mean(lambda z: h(x)*z * conjugate(h(y)*z)) == k
ms = mean(lambda z: (h(x)*z - h(y)*z)**2)
assert simplify(ms - (h(x)-h(y))**2) == 0 and limit(ms, y, x) == 0
points = (1, -1)
v = Matrix([h(x).subs(x, t) for t in points])
G = Matrix([[k.subs({x: t, y: s}) for s in points] for t in points])
assert G == v*v.T and G.is_positive_semidefinite

# Theorem 1 and (27), before integration against u.
terms = [(a,b), (b,a), (a,a), (b,b)]

def phase(r, s):
    return exp(I*(r*x-s*y))


rhs = sum(phase(r,s) for r,s in terms)/4
phi = (exp(I*a*x)+exp(I*b*x))/2
assert simplify(rhs - phi*conjugate(phi.subs(x,y))) == 0
diag = rhs.subs(y, x)
assert simplify(diag - (1+cos((a-b)*x))/2) == 0
assert simplify(diag - diag.subs(x,-x)) == 0
# (25): a mass at (a,b) contributes its swap and two diagonal marginals.
spectral = (phase(a,b)+phase(b,a)+phase(a,a)+phase(b,b))/4
predicted = spectral.subs({x:1,y:1}) - spectral.subs({x:-1,y:-1})
gap = G[0,0] - G[1,1]
assert predicted == 0 and gap != predicted
bound = abs(gap)/2
assert bound > 0
print('p. 25, (25) and (27): diagonal difference', predicted)
print('k(1,1), k(-1,-1):', G[0,0], G[1,1])
print('difference:', gap, 'maximum error at least:', bound)
print('OK')
