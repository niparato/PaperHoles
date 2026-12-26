from sympy import Rational, exp, integrate, log, simplify, solve, symbols

print('Theorem 5.5 (p. 5), Definition 5.1 (pp. 4-5), Eq. (5) p. 14, Theorem B.3 p. 16')
a, v = symbols('a v', real=True)
gamma, alpha = Rational(1, 2), 1
lo, mid, hi = 0, 1, 2
assert lo < mid < hi and 0 <= gamma < 1 and alpha > 0
states = ('s', 't')
P = {x: {'s': 0, 't': 1} for x in states}
r = dict.fromkeys(states, 0)
for row in P.values():
    assert set(row) == set(states) and min(row.values()) >= 0 and sum(row.values()) == 1


def integral(f):
    return integrate(f, (a, lo, hi))


def masses(f):
    return [integrate(f, (a, l, h)) for l, h in [(lo, mid), (mid, hi)]]


# Original soft Bellman fixed point, with t looping to itself.
u = 1 / integral(1)
H = -integral(u * log(u))
vt, = solve(v - (r['t'] + gamma * P['t']['t'] * v + alpha * H), v)
vt = vt.expand(log=True)
values = {'t': vt, 's': r['s'] + gamma * P['s']['t'] * vt + alpha * H}
for x in states:
    q = r[x] + gamma * sum(P[x][y] * values[y] for y in states)
    w = exp(q / alpha)
    assert w / integral(w) == u and integral(u*q) + alpha*H == values[x]
    assert simplify(values[x] - 2*log(2)) == 0
    print(x, 'optimal density', u, 'value', values[x])

pi = (1+a)/4
assert pi.is_polynomial(a) and pi.diff(a).is_positive
bounds = [pi.subs(a, x) for x in (lo, hi)]
assert 0 < bounds[0] < bounds[1] <= 1 and integral(pi) == 1
print('target', pi, 'bounds', bounds, 'integral', integral(pi))

# Definition 5.1: one arbitrary value per successor, not per action.
mu = {y: symbols('V_mu_' + y, real=True) for y in states if P['s'][y] > 0}
assert set(mu) == {'t'}
Q = r['s'] + gamma * sum(P['s'][y] * mu[y] for y in mu)
assert Q.diff(a) == 0
w = exp(Q / alpha)
Zextra = symbols('Zextra', nonnegative=True)
left, right = masses(w / (integral(w) + Zextra))
assert left.is_positive and simplify(left/right) == 1
forced = masses(w / integral(w))
target = masses(pi)
gaps = [abs(x-y) for x, y in zip(forced, target)]
assert target[0]/target[1] != left/right and gaps == [Rational(1, 8)]*2
print('Q', Q, 'masses', forced, target, 'absolute differences', gaps)
for x, y in (forced, target):
    ratio = x/y
    print(f'{ratio.p}:{ratio.q}')

# Eq. (5) at the original soft value: alpha log Z = V(s).
q_target = simplify(alpha * log(pi) + values['s'])
assert simplify(alpha*log(integral(exp(q_target/alpha))) - values['s']) == 0
assert simplify(exp((q_target-values['s'])/alpha) - pi) == 0
rhs = q_target / P['s']['t']
ends = [rhs.subs(a, x) for x in (lo, hi)]
assert ends[0] != ends[1] and rhs.diff(a) != 0
print('B.3 requires', mu['t'], '=', rhs, 'endpoints', ends)
corrected = rhs / gamma
assert simplify(corrected - 2*rhs) == 0 and corrected.diff(a) != 0
print('discount restored:', corrected)

# One intermediate state per pair (action, successor), with value (alpha log pi + V(s) - r)/gamma
# (Lemma 5.4); the terminal and A1 rewards of Proposition 5.6 are zero here, so only lengths are chosen.
v_new = (alpha*log(pi) + values['s'] - r['s']) / gamma
w = simplify(exp((r['s'] + gamma * P['s']['t'] * v_new) / alpha))
assert simplify(w/integral(w) - pi) == 0
assert simplify(alpha*log(integral(w)) - values['s']) == 0
len1, len2 = (1+a)**2/4, (1+a)**2/2
assert simplify(len1*exp(gamma*values['t']/alpha) + len2 - exp(v_new/alpha)) == 0
print('one state per pair: value', simplify(v_new), 'density', simplify(w/integral(w)), 'V(s)', alpha*log(integral(w)))
print('interval lengths of Lemma 5.4 with the zero rewards of Proposition 5.6:', len1, len2)
print('OK')
