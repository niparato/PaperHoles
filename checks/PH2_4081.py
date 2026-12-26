from fractions import Fraction as Q
from math import log, sqrt

R, slope, p = 64, 3, Q(1, 5)
tau = gamma = Q(1, 2)
beta, b1, C0, eps, decay, delta = 10, 0, 1, 1, 0, Q(1, 10)
sigma = (2, 2)
assert 0 < tau < 1 and int(2*tau) == 1
assert beta > 2 and Q(2, beta) < gamma < 1
assert C0 > 0 and eps > 0 and decay == 0 and 0 < delta < Q(1, 2)
# For T >= 2, 1/T lies in (0,1/2].
b = Q(1, 100)
assert 0 <= b1 < b < 1-Q(1, 2)
law = {(x, s*y): prob/2 for x, y, prob in [(1, tau, p), (-1, 2, 1-p)]
       for s in (-1, 1)}
assert sum(law.values()) == 1 and min(law.values()) > 0


def E(h):
    return sum(prob*h(g) for g, prob in law.items())


mu = tuple(E(lambda g: g[i]) for i in range(2))
grad2 = sum(x*x for x in mu)
# H is flat, then quadratic with curvature L, then linear.
L = 1
intercept = slope*slope - Q(L*slope**2, 2)
assert L*slope == slope and R > 0 and slope > 0
lo = [min(abs(g[i]) for g in law) for i in range(2)]
hi = [max(abs(g[i]) for g in law) for i in range(2)]
for i in range(2):
    assert hi[i] < slope
    assert E(lambda g: g[i]-mu[i]) == 0
    assert max(abs(g[i]-mu[i]) for g in law) <= sigma[i]
    assert E(lambda g: (g[i]-mu[i])**2) <= sigma[i]**2
assert lo[0] == hi[0] == 1 and mu[1] == 0
print('R, slope, intercept, L, sigma:', R, slope, intercept, L, sigma)
print('beta, delta, p, tau:', beta, delta, p, tau)
print('gradient:', *mu, 'squared:', grad2)
print('v/w bounds:', *(x*x for x in lo), *(x*x for x in hi))

# |m_prev| <= hi by convexity. Denominators lie in [eps, eps+hi].
first_min = (1-b)*lo[0]**2-b*hi[0]*lo[0]
small_max = (1-b)*lo[1]**2+b*hi[1]*lo[1]
large_min = (1-2*b)*hi[1]**2
assert small_max/eps < first_min/(eps+hi[0])
assert large_min/(eps+hi[1]) > Q(hi[0]**2, eps)
print('b, first minimum, small maximum, large minimum:',
      *map(float, (b, first_min, small_max, large_min)))
mask = {}
for g in law:
    sq = g[1]**2
    sign = 1 if sq > 1 else -1
    mask[g] = (tau, 1/tau) if sign > 0 else (1/tau, tau)
    other = (g[0], -g[1])
    assert law[g] == law[other]
    print('sample', *g, 'probability', law[g], 'masked first', mask[g][0]*g[0])
assert E(lambda g: mask[g][0]*g[0]) == 0
for g in law:
    assert mask[g] == mask[g[0], -g[1]]
# Polynomial coefficients in ascending order, from the two mask values.
u, v = mask[1, tau][0], mask[-1, 2][0]
coeff = [-(1-b)*v-b*v, (1-b)*(u+v)+b*(2*v-(u-v)), 2*b*(u-v)]
c, l, q = [200*x for x in coeff]
assert c < 0 < l and q > 0
left, right = p, Q(21, 100)
assert q*left**2+l*left+c < 0 < q*right**2+l*right+c
floor = Q(33, 100)
assert 0 < left < right < Q(1, 2) and (1-2*right)**2 > floor
# For either probability the fair signs center coordinate two;
# coordinate one differs from its mean by at most its range.
assert 2*hi[0] <= sigma[0] and hi[1] <= sigma[1]
print('quadratic:', q, l, c, 'bracket:', float(left), float(right), 'gradient squared >', float(floor))
D = 1/(1-b)
ba = b*max(u, v)
residual = 3
assert max(u, v)*hi[0]+ba*2*hi[0] <= residual
# Doob factor 2; geometric lag weights sum to at most one.
centered = 2*D*residual
lag = 2*D*2*hi[0]
initial = D**2*hi[0]
second = 2*D*max(m[1] for m in mask.values())*hi[1]
assert C0/eps == 1 and centered+ba*(lag+initial) < 7 and second < 9
print('D, ba upper bound:', D, float(ba), 'maximal L2 bounds:', centered, lag, initial, second)
energy = 7**2+9**2
exit_bound = Q(energy, R**2)
target = 1-2*delta
print(f'stay >= 1-{energy}/{R**2} = {float(1-exit_bound)}; success required:', target)
assert grad2 > 0 and exit_bound < target

# Lemma E.9: divide out the positive eta_1/a_{1,1}.
alpha = max(m[0] for m in mask.values())
noise_mean = E(lambda g: mask[g][0]/alpha*(g[0]-mu[0]))
drift = -mu[0]*noise_mean
print('normalized masked noise:', noise_mean, 'scaled mean:', drift, 'required:', 0)
assert Q(gamma, alpha) > Q(2, beta) and drift > 0
# Also compute the unscaled first step directly with (11).
T = 4
b2 = 1-Q(1, T)
eta1 = C0*sqrt(1-b2)*sqrt(1-b2)/(1-b1)
a = sqrt((1-b2)*(1+log(T/delta))*(sum(s*s for s in sigma)+2*grad2))+eps
actual = E(lambda g: -eta1*mask[g][0]/alpha*mu[0]*(g[0]-mu[0])/a)
assert actual > 0 and abs(actual-eta1*drift/a) < 1e-15
print('T, first mean:', T, actual)
print('Theorem 4.2; Assumptions 4.1, 4.2, 4.4; equation (11); Lemma E.9 pp. 30-31')
print('OK')
