from sympy import (Rational, S, diff, exp, integrate, log, oo, pi, simplify,
                   sqrt, symbols)

print('Theorem 4.1 (13), Section 4.1.2, p. 4; (16), (19), p. 5')
print('Appendix A.5: (76), (79)-(82), pp. 18-19; Assumption A.2, p. 19')
C = T = t = 1
w = 2
assert C*T == 1 and 1 <= t <= T and (t < w or t > T-w)
e = Rational(1, 10)
a = b = S.One
assert a > 0 and b > 0
mlo, mhi, slo, shi = -e, e, e/2, 2*e
assert all(x.is_finite for x in (mlo, mhi, slo, shi))
assert mlo < 0 < mhi and 0 < slo < e < shi
s, u, r = symbols('s u r', positive=True)
assert simplify(log(1 + exp(log(exp(s)-1))) - s) == 0
print(f'epsilon = {float(e)}, scale range = [{slo}, {shi}]')

# r is |Z|. Its density accounts for both signs.
rho = 2*exp(-r**2/2)/sqrt(2*pi)
def mean(f):
    return integrate(f*rho, (r, 0, oo))

assert mean(1) == 1 and mean(r**2) == 1
assert mean((e*r)**2) == e**2  # integrable envelope 1 + Y^2

# Equations (16) and (19) at m=0, with absolute target mean d.
def terms(d):
    scale = e*u
    fisher = sqrt((d**2 + 2*(scale-e)**2)/e**2)
    kl = (d**2 + e**2)/(2*scale**2) + log(scale/e) - S.Half
    return simplify(a*fisher), simplify(b*kl)

f, k = terms(e*r)
assert simplify(f**2 - r**2 - 2*(u-1)**2) == 0
# Reverse triangle inequality bounds the norm difference quotient.
bound = sqrt(diff(f**2, u, 2)/2)
assert bound == sqrt(2)
df = diff(f, u).subs(u, 1)
assert df == 0  # r > 0 almost surely
K = simplify(mean(k))
assert simplify(K - log(u) - 1/u**2 + S.Half) == 0
slope = mean(df) + diff(K, u).subs(u, 1)
assert slope == -b < 0 and shi/e > 1
print('Fisher quotient bound:', bound, 'expected KL:', K, 'risk derivative:', slope)

observed = mean((f+k).subs(u, 1))
fo, ko = terms(0)
oracle = (fo+ko).subs(u, 1)
assert simplify(observed - sqrt(2/pi) - S.Half) == 0
assert observed > oracle and oracle == 0
print('Risk at truth: observed target', observed, 'oracle', oracle)
print('OK')
