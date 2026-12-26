from sympy import Abs, Rational, log, solve, sqrt, symbols

print('Theorem 4.10; Assumptions 2.1-2.4; Definition 4.8; Lemma 4.9(ii); C.6-C.7 (p. 14)')
d, alpha = 1, Rational(1, 2)
L, sigma, noise = Rational(1, 4), 1, 0
eps, delta, C = Rational(1, 64), Rational(1, 8), 2
x, s, lam = symbols('x s lambda', real=True)
a, r = symbols('a r', positive=True)
T, n, N = symbols('T n N', positive=True, integer=True)


def f(z):
    return 1 - (z - Rational(3, 4))**2 / 8


slope = f(x).diff(x)
peak, = solve(slope, x)
assert slope.diff(x) < 0 and 0 < peak < 1
low = min(f(0), f(1))
steep = max(abs(slope.subs(x, i)) for i in (0, 1))
assert 0 < low <= f(peak) <= 1 and 0 < steep < L
assert 0 <= alpha <= d
left, right = solve(f(x) - (f(peak) - a), x)
width = (right-left).simplify()  # intersecting with [0,1] only shortens it
assert width == 2*sqrt(8)*a**(d-alpha)
assert (lam**2 * sigma**2 / 2 - lam * noise).is_nonnegative
print('peak', peak, 'range', low, f(peak), 'max slope magnitude', steep, 'L', L)
print('alpha', alpha, 'length bound', width)

assert 0 < delta < 1 and eps > 0 and C >= 1
mean = n * (f(s) + noise) / n
radius2 = 2 * sigma**2 * log(2*N*T/delta) / n
assert (2*N*T/delta - 1).is_positive and mean == f(s)
assert mean-r < f(s) < mean+r
print('radius squared', radius2)

# For each cone, u_i = low + excess + gap, distance = D + extra.
# For the upper bound use the cone with gap zero, distance <= diameter.
excess, gap, D, extra = symbols('excess gap D extra', nonnegative=True)
m = low + excess
diameter = 1-0
cone = m + gap + L*(D+extra)
for sign in (-1, 1):
    assert (cone + sign*L*D - m).expand().is_nonnegative
    upper = m + L*diameter + max(sign, 0)*L*diameter
    ratio = upper/m
    worst = ratio.subs(excess, 0)
    assert ratio.diff(excess).simplify().is_negative and worst < C
    print('sign', sign, 'score ratio at most', worst, '<', C)

cut = Rational(1, 4)
assert 0 < cut < peak and slope.subs(x, cut) > 0
# b is the rightmost sample; h is the remaining distance to cut.
h = symbols('h', positive=True)
b = cut-h
candidate = (b+cut)/2
assert b < candidate < cut and (f(candidate)-f(b)).expand().is_positive
# The envelope dominates f by Lipschitz continuity; all LCBs are below f(b).
cover = peak-cut
regret = f(peak)-f(b)
floor = regret.subs(h, 0)
assert (regret-floor).expand().is_positive and floor > eps
failure = cut  # uniform initial point on [0,1]
assert failure > delta
print('midpoint', candidate, 'regret >', floor, 'epsilon', eps, 'failure >=', failure, 'delta', delta)
print('success <=', 1-failure, 'required', 1-delta, 'shortfall >=', failure-delta)

ell = mean-r
U = mean+r+L*Abs(x-s)
assert (U-ell).is_positive
score = U-L*Abs(x-s)
assert not score.has(x) and score.subs(x, s) == score
eta = eps/(6*L)
x0 = s+eta
assert x0-eta == s and (x0+eta).subs(s, cut) <= 1
assert Abs(x0-s) == eta and Abs(s-s) <= eta/4
actual = score.subs(x, s)
bound = U.subs(x, s)-L*eta/4
assert actual > bound and cover > C*eta
print('coverage >', cover, 'target', eta, 'score', actual, 'claimed upper bound', bound, 'excess', actual-bound)
print('OK')
