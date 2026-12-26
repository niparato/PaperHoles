from sympy import (Matrix, Min, Rational, cos, diff, integrate, pi, simplify, sin,
                   sqrt, symbols, zeros)

print('Theorem 3.4; Assumptions 2.1, 3.3; p. 15 uses Theorem 3.2')
K = symbols('K', positive=True, integer=True)
t, u = symbols('t u', real=True)
b = symbols('b', positive=True)
H, pS, d0, d = 2, 1, 16, 256
X, Y, R, delta = 1, b + 1, 2, Rational(1, 10)
assert 0 < delta < 1 and pS < d0 < d and d0**2 == d
print(H, pS, d0, d, delta)
e = zeros(d, 1)
e[0] = 1
signs = (-1, 1)
for theta in signs:
    for a in signs:
        for w, x, mean in [(theta*e.T, a*e, theta*a), (zeros(1,d), zeros(d,1), 0)]:
            assert w.shape == (pS,d) and sum(v != 0 for v in w) <= d0
            assert w.norm() <= R and x.norm() <= X
            assert (w*x)[0] == mean and abs(mean) + b <= Y
        assert a*(theta*a) == theta
        for s in (-1, 0, 1):  # the three sign regions
            rewards = (0, int(s >= 0))
            assert len(rewards) == H and all(0 <= r <= 1 for r in rewards)

# Interior expressions; both vanish at the support endpoints.
g = cos(pi*t/(2*b))/sqrt(b)
q = g**2
assert all(g.subs(t, a*b) == 0 for a in signs)
assert q.subs(t, -t) == q
assert integrate(q, (t,-b,b)) == 1 and integrate(t*q, (t,-b,b)) == 0
sigma = (b-(-b))/2  # Hoeffding
assert sigma == b
# In particular even the standard deviation grows proportionally to b.
variance = simplify(integrate(t**2*q, (t,-b,b)))
assert simplify(variance/b**2).is_positive
print('variance', variance)
# q decreases on [0,b] since sin(pi*t/b) is nonnegative there.
dq = diff(q,t)
assert simplify(dq + pi*sin(pi*t/b)/(2*b**2)) == 0
chi = simplify(-2*integrate(dq, (t,0,b)))
assert chi == 2/b and q.subs(t,0) == 1/b
norm = sqrt(integrate(diff(g,t)**2, (t,-b,b)))
assert norm == pi/(2*b)
value = {m: integrate(q, (t,-m,b)) for m in signs}
gap = simplify(value[1]-value[-1])
assert simplify(gap-integrate(q,(t,-1,1))) == 0
assert simplify(gap-1/b-sin(pi/b)/pi) == 0
scale = 8*sqrt(K)
assert scale.subs(K,1) > 1 and diff(scale,K).is_positive  # so 0 < pi/b < pi and gap >= 1/b
print('gap', gap, 'chi', chi, 'derivative norm', norm)

tv = simplify((sqrt(K)*2*norm).subs(b,scale))
p = (1-tv)/2
assert tv == pi/8 and p > Rational('0.3036') > delta
lower = simplify(K/(2*scale))
base = simplify(H**2*chi.subs(b,scale)*pS*sqrt(d0*d*K))
assert lower == sqrt(K)/16 and base == 64
print('TV <=', tv, 'failure probability >=', p, '> 0.3036')
print('regret >=', lower, 'claimed prefactor', base)
# Ratio to the displayed bound grows as a positive power, beating any polylog.
assert simplify(lower/base).as_powers_dict()[K] > 0
for a in signs:
    total = sum((u-theta*a)**2 for theta in signs).expand()
    assert total == 2 + 2*u**2
    minimum = total.subs(u,0)
    assert (total-minimum).is_nonnegative
    assert (a*e.T).norm()**2 == 1
budget = symbols('beta', positive=True)
print('joint discrepancy >=', minimum*K, 'joint allowance', 2*(budget+1))
# Eventually beta + 1 <= K/2 for any polylogarithmic beta.
assert minimum*K > 2*(K/2) and p > delta

# Repair: the corrected factor is chi*(sigma + m + m*X).
ch, sg, m, xf, c, rho, lg, M = symbols('ch sg m xf c rho lg M', positive=True)
factor = ch*(sg + m + m*xf)
# A change of unit s -> c*s leaves it unchanged, while chi alone is divided by c.
assert simplify(factor.subs({ch: ch/c, sg: c*sg, m: c*m}, simultaneous=True) - factor) == 0
# Radius for responses divided by sigma, multiplied back by sigma**2 (lg is the logarithm in beta).
beta_sigma = (sg**2*(1 + 2*rho/sg**2 + 32*lg)).expand()
assert beta_sigma == sg**2 + 2*rho + 32*sg**2*lg
# A density with variation chi is at most M = chi/2, so its variance is at least that of the
# uniform density of height M. This gives chi*sigma >= 1/sqrt(3).
least = integrate(t**2*M, (t, -1/(2*M), 1/(2*M)))
assert simplify(2*M*sqrt(least) - 1/sqrt(3)) == 0 and simplify(chi*sigma) == 2
# In the example the corrected bound is above the largest possible regret K*gap <= 2*K/b.
fixed = simplify((H**2*factor.subs({ch: chi, sg: sigma, m: 1, xf: X})*pS*sqrt(d0*d*K)).subs(b, scale))
largest = simplify(2*K/scale)
assert simplify(fixed - 512*sqrt(K) - 128) == 0 and simplify(largest - sqrt(K)/4) == 0
# With a = chi*sqrt(beta+m**2) >= chi*sigma >= 1/sqrt(3): min(2, a*w) <= 2*sqrt(3)*a*min(1, w).
# For w <= 1 the left side is at most a*w; for w > 1 it is at most 2 <= 2*sqrt(3)*a.
for a in (1/sqrt(3), Rational(1), Rational(10)):
    for w in (Rational(1, 100), Rational(1, 2), Rational(1), Rational(5), Rational(1000)):
        assert Min(2, a*w) <= 2*sqrt(3)*a*Min(1, w)
print('Repair: (4) with Y**2 (Gerchinovitz, 2013), (5) as on p. 14, minimum in (16), pp. 15-16')
print('radius', beta_sigma, 'chi*sigma >=', simplify(2*M*sqrt(least)))
print('corrected bound in the example', fixed, 'largest regret', largest)
print('OK')
