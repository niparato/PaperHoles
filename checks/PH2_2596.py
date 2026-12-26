from fractions import Fraction as F

N = K = M = R = 1
T = 2
eta = F(1, 30)
L, mu, theta = 3, 1, 1
delta, Delta, variance = F(1, 2), 0, 0
r = [0, F(1, 2)]
x0 = F(0)
assert 0 < eta <= F(1, L)
assert M % K == 0 and M // K == N // K == 1


def psi(x):
    # Area under the tent from 0 to |x|, with orientation.
    z = min(abs(x), F(1))
    return (1 if x >= 0 else -1) * (z - z*z/2)


def f(t, x):
    return 1 + x*x + t*psi(x)


def grad(t, x):
    return 2*x + t*max(0, 1-abs(x))


knots = list(map(F, [-2, -1, 0, 1, 2]))
# The outer intervals extend to infinity with constant psi.
peak = max(abs(psi(x)) for x in knots)
assert peak <= theta*abs(r[1]-r[0]) <= theta*delta
m = []
c = [x0]
for t in range(T):
    cluster = [r[t]] * N
    assert max(cluster)-min(cluster) <= Delta
    for s in range(T):
        assert abs(t-s)*peak <= theta*abs(r[t]-r[s])
    roots = set()
    for a, b in zip(knots, knots[1:]):
        ga, gb = grad(t, a), grad(t, b)
        slope = (gb-ga)/(b-a)
        assert mu <= slope <= L
        assert f(t, b)-f(t, a) == (ga+gb)*(b-a)/2
        if ga <= 0 <= gb:
            roots.add(a-ga/slope)
    optimum, = roots
    m.append(f(t, optimum))
    assert grad(t, optimum) == 0 and 2*m[t]-1 >= 0
    x = c[t]
    for _ in range(R):
        samples = [grad(t, x)] * (M//K)
        mean = sum(samples)/len(samples)
        assert mean == grad(t, x)
        assert sum((g-mean)**2 for g in samples)/len(samples) <= variance
        x -= eta*mean
    c.append(x)
    print('event', t, 'minimizer', optimum, 'minimum', m[t], 'model', x)

q = (1-eta*mu)**R
initial = f(0, x0)-m[0]
noise = F(variance+8*L*theta*Delta, M//K)
drift = 3*theta*(Delta+delta)*q
scale = L*eta/(2*mu)
assert initial == noise == 0 and 0 < q < 1
lhs = f(t, c[t+1])-m[t]
rhs = q**t*initial + scale*(noise+drift)
assert lhs > rhs == q**T*initial + scale*(noise+drift)
assert scale*drift < lhs <= drift <= drift/(1-q)
print('q', q, 'factor', f'{L*eta.numerator}/{2*mu*eta.denominator}')
print('Theorem 4 (p. 18), recurrence (p. 19):', drift, 'scaled:', scale*drift)
print('excess', lhs, 'bound', rhs, 'difference', lhs-rhs)
print('limits at zero step:', f(t, x0)-m[t], initial, 'geometric allowance:', drift/(1-q))
print('OK')
