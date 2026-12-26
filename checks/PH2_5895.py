from fractions import Fraction as Q
from math import isqrt

K, T = 1, 1024
gamma, eps, decay = Q(5, 2), Q(1, 4), 0
b1, b2 = Q(1, 1000), Q(1, 500)
x1 = Q(1)
radius = G = Ginf = 2
D = Dinf = Q(5, 2)
lo, hi = Q(3, 4), Q(5, 4)


def f(x):
    return x*x/2 if abs(x) <= radius else radius*abs(x) - Q(radius**2, 2)


def grad(x):
    return max(-radius, min(radius, x))


# The outer lines meet the quadratic with matching slopes at both joins.
for sign in (-1, 1):
    x = Q(sign * radius)
    assert f(x) == sign*radius*x - Q(radius**2, 2)
    assert grad(x) == x == sign*radius
assert grad(0) == 0 and radius <= min(G, Ginf)
assert 0 < b1 < b2 < 1 and 1-b2 <= (1-b1)**2
assert gamma > 0 and eps > 0 and K == 1 and decay == 0
print('gamma, epsilon, betas:', gamma, eps, b1, b2)
print('beta condition:', 1-b2, (1-b1)**2)

# The omitted epsilon is not the cause. With beta_1 = 0 the moments at the
# points 1 and -1 are m_hat = x and v_hat = 1, whatever beta_2 is.
for e in (Q(0), Q(1, 10**8), eps, Q(9)):
    rate = 2*(1+e)
    assert all(grad(x) == x and x - rate*x/(1+e) == -x for x in (Q(1), Q(-1)))
print('beta_1 = 0, gamma = 2(1+epsilon): points alternate between 1 and -1')

# Induction: past weight b*(1-b**(t-1))/(1-b**t) <= b.
assert 0 < lo <= abs(x1) <= hi <= radius
assert 2*hi <= min(D, Dinf) and hi <= D
em = b1 * (2*hi)
ev = b2 * (hi**2-lo**2)
eroot = ev / (2*lo)
assert lo+eps >= 1 and hi/(hi+eps) <= 1
err = gamma*(em+eroot)
print('moment, square root and update bounds:', em, ev, eroot, err)


def F(s):
    return gamma*s/(s+eps)-s


slope = gamma*eps/(lo+eps)**2-1
assert slope < 0 and lo <= F(hi)-err <= F(lo)+err <= hi
print('interval, max derivative, image:', lo, hi, slope, F(hi), F(lo))

# Equation (3): sqrt(v_hat) <= hi and gradient norm <= hi*sqrt(T).
root = isqrt(T)
assert root > 0 and root**2 == T
loss = f(lo)-f(Q(0))
coeff = (D**2*hi/gamma + (1+gamma)*Ginf*hi)/(2*(1-b1))
ceiling = 6
assert loss > 0 and coeff < ceiling
lower, upper = loss*T, ceiling*root
assert lower > upper > coeff*root
print('loss floor, sqrt(T) coefficient:', loss, coeff, '<', ceiling)
print('T, regret floor, strict upper bound, gap threshold:', T, lower, upper, lower-upper)
print('Corollary 1, p. 13: average regret >=', loss)

# Inequality on p. 18 with K = 1: m_t = (1-b1**t)*m_hat and v_t <= v_hat.
# The quotient (s-em)/(s+eroot) increases with s, so its minimum is at s = lo.
assert 4*(b1*(1-b1))**2 <= b2*(1-b2)  # a <= 1/2 in Lemma 2, p. 14
m_floor = (1-b1)*(lo-em)
quotient, shown, per_step = m_floor/(lo+eroot), Q(99, 100), Q(7, 4)
swap = (1+gamma)*Ginf*hi
assert quotient > shown and gamma*shown*m_floor > per_step
print('p. 18: |m_t|/sqrt(v_t) >=', float(quotient), '>', shown)
print('p. 18: sum >= T *', per_step, ' replacement <= sqrt(T) *', swap)

# Decaying rate gamma/sqrt(t): f'(x) = min(max(x,0),1)/4, so f(x) = x^2/8 on [0,1].
c = beta2 = e = Q(1, 4)
gamma1, D1, x, v, regret, squares = Q(2), 1, Q(1), Q(0), Q(0), Q(0)
assert 1-beta2 <= 1  # condition on the betas with beta_1 = 0
for t in range(1, 41):
    g = c*max(Q(0), min(Q(1), x))
    assert x in (0, 1)
    regret += c*x*x/2
    squares += g*g
    v = beta2*v + (1-beta2)*g*g
    v_hat = v/(1-beta2**t)
    if g:  # only the first step moves; there gamma_1 = gamma and sqrt(v_hat) = g
        assert t == 1 and v_hat == g*g
        x -= gamma1*g/(g+e)
    assert squares == c*c
    limit = (1+gamma1)*c*c/2
    if t >= 3:  # regret > D^2*sqrt(t*v_hat)/(2*gamma) + limit
        assert regret > limit
        assert (regret-limit)**2 > D1**4*t*v_hat/(2*gamma1)**2
assert x == 0
print('decaying rate: regret, limit of the bound, T*v_hat at T = 40:',
      regret, limit, float(t*v_hat))
print('OK')
