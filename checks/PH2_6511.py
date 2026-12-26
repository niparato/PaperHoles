from decimal import Decimal, getcontext
from fractions import Fraction as F
from itertools import product

getcontext().prec = 50
states = (0, 1)
x0 = 0
assert x0 in states
lo, hi = F(49, 100), F(51, 100)
assert 0 < lo < hi
print('Eq. (21); C.1-C.4:', f'[{float(lo):.2f},{float(hi):.2f}]')

# kappa(t) = t, tau(t) = -log(1-t)
t = (Decimal(0), 1 - Decimal(-2).exp())
assert 0 == t[0] < t[1] < 1
tau = [-(1 - z).ln() for z in t]
steps = [F(b - a) for a, b in zip(tau, tau[1:])]
assert all(h > 0 for h in steps)
assert all(1 <= b/a <= 1 for a, b in zip(steps, steps[1:]))
h, = steps

# Time polynomials in tau, in increasing powers, including self labels.
u = {(x, s): (F(1, 2), 0, 0) for x, s in product(states, repeat=2)}
for x in states:
    assert sum(u[x, s][0] for s in states) == 1
    for s in states:
        a, b, c = u[x, s]
        assert b == 0 and abs(2*c) <= 0
        assert lo <= a <= hi
        for y in states:
            assert abs(a - u[y, s][0]) <= int(x != y)

r0 = prev = 0
mu = {}
for s in states:
    cur = u[x0, s][0]
    beta = F(r0, 2)
    estimate = h*((1 + beta)*cur - beta*prev)
    mu[s] = min(hi, max(lo, estimate/h))
    assert lo <= mu[s] <= hi and h*mu[s] == estimate

# Each possible left limit has one active channel. C_Phi = 1 suffices:
# both |log(a/b)| and |1-a/b| are bounded by hi/lo - 1.
assert hi/lo - 1 <= 1

def breg(a, b):
    ratio = a/b
    return F((Decimal(ratio.numerator)/ratio.denominator).ln())*a - a + b

for x in states:
    s = 1 - x
    live = u[x, s][0]
    frozen, b, c = u[x0, s]
    integral = h*frozen + b*h**2/2 + c*h**3/3
    avg = integral/h
    terms = (h*abs(live-frozen), h*abs(frozen-avg), h*breg(avg, mu[s]))
    path = h*breg(live, mu[s])
    assert path == 0 and all(v == 0 for v in terms)
    print('x =', x, 'p. 15 (25), (27):', mu[s], path, 'p. 17 (36):', *map(str, terms))

rates = {u[x, 1-x][0] for x in states}
rate, = rates
mean = h*rate
assert mean == h*mu[1-x0]
print('h =', h, 'Poisson mean =', mean)
z = Decimal(mean.numerator)/mean.denominator
p = (1 - (-2*z).exp())/2  # odd count by Poisson generating function
q = z*(-z).exp()           # exactly one event
kl = p*(p/q).ln() + (1-p)*((1-p)/(1-q)).ln()
assert 0 < q < p < 1 and kl > path and kl > sum(terms)
print(f'p = {p:.8f}, q = {q:.8f}, KL = {kl:.8f}')

# Repair: one step of one coordinate, start label 0, m[s] = h*mu(s), a = sum of m[s] over s != 0, c = a + m[0].
# The closed form of the law under Q is compared with the power series of the matrix exponential.
const = 1/(2*(1 - Decimal(-1).exp()))
stay = Decimal('0.8')
assert const <= stay
for i, j in product(range(-8, 5), repeat=2):
    a, m0 = Decimal(2)**i, Decimal(2)**j
    m = [m0, a/4, 3*a/4]
    c = a + m0
    g, one = (1 - (-c).exp())/c, (-a).exp()
    jump = [1 - a*g, m[1]*g, m[2]*g]        # Q
    leap = [1 - a*one, m[1]*one, m[2]*one]  # Algorithm 1: a change needs exactly one event
    v = series = [Decimal(1), Decimal(0), Decimal(0)]
    for k in range(1, 200):
        v = [(m[s]*sum(v) - c*v[s])/k for s in range(3)]
        series = [y + w for y, w in zip(series, v)]
    assert max(abs(y - w) for y, w in zip(series, jump)) < Decimal('1e-25')
    logs = [(y/w).ln() for y, w in zip(jump, leap)]
    assert max(logs[1:]) <= a and logs[0] <= const*a*c
factor = 1 + stay
print(f'log ratio <= a (changed), <= {const:.3f} a c <= {stay} a c (unchanged); constant {factor}')

# The example with N equal steps: the three terms stay 0, so the new term has to cover KL alone.
D, V, M, tau_N = 1, 2, Decimal(51)/100, 2
for N in (1, 4, 16, 64):
    flip = (Decimal(-1)/N).exp()/N
    q = (1 - (1 - 2*flip)**N)/2
    kl = p*(p/q).ln() + (1-p)*((1-p)/(1-q)).ln()
    new = factor*D*V**2*M**2*tau_N*tau_N/N
    assert 0 < kl <= new
    print(f'N = {N}: KL = {kl:.2e}, new term = {new:.3f}')
print('OK')
