from fractions import Fraction
from math import exp, sqrt

import sympy as sp

# A deterministic prompt illustrates the almost-sure argument in the text.
x = [Fraction(1), Fraction(2), Fraction(3)]
mu = Fraction(1)
y = [mu * z for z in x[:2]]
assert y == [1, 2]
assert sum(x) / len(x) == 2
assert sum(z*z for z in x) == 14
assert min(x) == 1 and max(x) == 3

def predict(a, w):
    logits = [float(a*a*w*x[-1]*z) for z in x]
    top = max(logits)
    weights = [exp(z-top) for z in logits]
    return float(a) * sum(float(z)*v for z, v in zip(x, weights)) / sum(weights)

for a in [1, 2, 10]:
    assert predict(a, 0) == 2*a
    for w in [-1, 0, 1]:
        assert predict(-a, w) == -predict(a, w)
assert abs(predict(2, 1)/2 - 3) < 1e-5
assert abs(predict(2, -1)/2 - 1) < 1e-5
# Both signs of the Rademacher variable can choose either sign of a.
for sign in [-1, 1]:
    for a in [1, 2, 10]:
        assert sign * predict(sign*a, 0) == 2*a
# The input-weight norm and embedding norm grow without bound, while the
# chosen attention equals its center and lies in the global ball.
center = global_ideal = w = 0
gamma = 1
assert abs(w-center) <= gamma and abs(w-global_ideal) <= gamma
for a in [1, 2, 10]:
    assert sqrt(sum(float((a*z)**2) for z in x)) == sqrt(14)*a
assert 0 < Fraction(1, 2) < 1
assert 1*1 + 1**2 == 2  # D
# Conditional strong-law limits of the softmax sums per context token.
z, b, q, a, w = sp.symbols('z b q a w', real=True)
M = sp.simplify(sp.integrate(sp.exp(b*z-z**2/2)/sp.sqrt(2*sp.pi),
                             (z, -sp.oo, sp.oo)))
assert M == sp.exp(b**2/2)
output = sp.simplify(a * (M.diff(b)/M).subs(b, a**2*w*q))
assert output == a**3*w*q and output.subs(a, -a) == -output
G, h, delta = sp.symbols('G h delta', nonnegative=True)
for direction in (-1, 1):
    g = direction*G
    attention = g + direction*gamma
    assert sp.Abs(attention-g) == gamma and sp.Abs(attention) >= 1
    for center in (g-delta, g+delta):
        assert sp.expand((gamma+delta)**2-(attention-center)**2) >= 0
    for query in (h, -h):
        values = [output.subs({a: s, w: attention, q: query}) for s in (-1, 1)]
        rad = sum(sp.Max(*(sign*v for v in values)) for sign in (-1, 1))/2
        assert sp.simplify(rad-sp.Abs(attention*query)) == 0
T = sp.symbols('T', positive=True)
L, r = sp.symbols('L r', positive=True)
rate = L*sp.sqrt(2*r*sp.log(T/r)/T)
assert sp.limit(rate, T, sp.oo) == 0
assert rad.subs(h, 1) > sp.limit(rate, T, sp.oo)
# Lemma 4.3: the ball of attention scalars alone keeps the diameter of the
# parameter set constant, while its bound (15) tends to zero.
ideal = sp.symbols('ideal', real=True)
gamma_eff, L_G = sp.symbols('gamma_eff L_G', positive=True)
diameter = sp.Abs((ideal+gamma_eff) - (ideal-gamma_eff))
assert diameter == 2*gamma_eff
assert sp.limit(L_G*sp.sqrt(r/T), T, sp.oo) == 0
# Condition (13): at W_in=0 the output is the same for every attention scalar.
assert {predict(0, v) for v in (-2, -1, 0, 1, 2)} == {0}
print('Gaussian MGF:', M, 'output limit:', output, 'rate limit: 0')
print('Lemma 4.3 (p. 4): diameter >=', diameter, 'but (15) tends to 0; (13) fails at W_in=0')
print('t=2 m=1 d=1 d_m=1 gamma=1 delta=1/2 D=2')
print('x=(1,2,3), mean=2, min=1, max=3, f_a=2a')
print('squared embedding norm=14 a^2; norm=sqrt(14)|a|')
print('p. 16, Theorem 4.1, Definition 4.1, Lemma 4.2, Assumption 4.1')
print('OK')
