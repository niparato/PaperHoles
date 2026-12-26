from sympy import (Rational as Q, symbols, integrate, exp, oo, simplify, log,
                   limit, sqrt, summation, diff, pi, S)

x, u, t = symbols('x u t', positive=True)
j, ell, n = symbols('j ell n', integer=True, positive=True)
d = alpha = beta = sigma = 1
arms = (-1, 1)
assert alpha <= d and sigma > 0
noise = S.Zero
lam = symbols('lam', real=True)
assert noise == 0 and (lam**2*sigma**2/2 - log(exp(lam*noise))).is_nonnegative
spacing, radius = 4, Q(3, 2)
w = 2**(-ell)/(ell*(ell+1))
assert spacing > 2*radius and w.subs(ell, 1) <= radius-1
assert simplify(w.subs(ell, ell+1)/w - ell/(2*(ell+2))) == 0
triangle = (1-x/w)/2
mass = simplify(2*integrate(triangle, (x, 0, w)))
core = simplify(2*integrate(triangle, (x, 0, w/2)))
level = simplify(2**ell*mass)
tail = simplify(summation(level, (ell, n, oo)))
base = exp(-x)/4
base_mass = 2*integrate(base, (x, 0, oo))
assert base_mass == tail.subs(n, 1) == Q(1, 2)
length = summation(2**ell*2*w, (ell, 1, oo))
# For u <= 1/4 integrate beyond the crossing; otherwise use full mass.
small = 2*integrate(base, (x, -log(4*u), oo))
assert small == 2*u and base_mass <= small.subs(u, Q(1, 4))
assert length + small/u == 4
print('level, tail, core fraction, length:', level, tail, simplify(core/mass), length)

slopes, gaps = [], []
for sign in arms:
    plateau = [(1+S(a)*sign)/2 for a in arms]
    edge = [(1+a*sign*(radius-x))/2 for a in arms]
    for reward, top in zip(edge, plateau):
        assert reward.subs(x, radius-1) == top and reward.subs(x, radius) == Q(1, 2)
        slopes.append(abs(diff(reward, x)))
    gaps.append(max(plateau)-min(plateau))
    assert simplify(sign*(edge[1]-edge[0])) == radius-x
assert max(slopes) == Q(1, 2) and set(gaps) == {1}
margin = simplify(2*u*summation(base.subs(x, spacing*j-radius), (j, 1, oo)))
# exp(radius) < exp(spacing) and exp(spacing) >= 1 + spacing > 2.
assert simplify(margin/u - exp(radius)/(2*(exp(spacing)-1))) == 0
assert radius < spacing and 1 + spacing > 2
print('L, gap, margin:', max(slopes), gaps[0], margin)
# j >= ell, so this bounds all unit neighborhood masses at level ell.
unit = mass + 2*base.subs(x, spacing*ell-1)
assert limit(unit, ell, oo) == 0 and triangle.subs(x, 0) == Q(1, 2)

# 2^n >= 4 T^2. Bound T times the largest tail triangle by 1/(8n).
visited = simplify(t*mass.subs(ell, n).subs(2**(-n), 1/(4*t**2)))
assert simplify(visited*8*n) == 1/(t*(n+1))
remaining = simplify(tail*core/mass - 1/(8*n))
wrong = [sum(a != s for s in arms)/S(len(arms)) for a in arms]
p = remaining*min(wrong)
threshold = t*p/2
azuma = simplify(threshold**2/(2*t))
assert remaining == 1/(4*n) and threshold == t/(16*n)
assert azuma == t/(512*n**2)
print('visited bound, remaining, p, threshold, exponent:', visited, remaining, p, threshold, azuma)

fixed = 1-Q(beta*min(d, alpha+1), min(d-1, alpha)+max(1, d*beta)+2*beta)
assert beta != Q(1, d+2)
adaptive = 1-min(Q((alpha+1)*beta, alpha+(d+2)*beta), beta)
kp = Q(2*beta, d+2*beta)
assert d < alpha+1 and beta <= Q(1, d)
print('Theorem 4 (15), Theorem 6 (20), k powers:', fixed, adaptive, kp)
# Use T^kp <= k <= 2 T^kp and n <= 2 log_2 T + 3 for T >= 1.
nmax = 2*log(t)/log(2)+3
lower = threshold.subs(n, nmax)
assert limit(azuma.subs(n, nmax)/log(t), t, oo) == oo
b = sqrt(2*sigma**2*log(d*t**(2*d+2)*len(arms))/t**kp)
eps = 4*b
floor = triangle.subs(x, w/2)
assert floor == Q(1, 4)
for cutoff in (eps, 2*t**kp/(t*(eps/sqrt(2))**d), (t*floor)**(-Q(1, d+2)), 1/t):
    assert limit(cutoff, t, oo) == 0
I2 = t*eps**d
I1 = (t**adaptive+t**(1-beta))*log(t)
print('pp. 21, 22, 26: (98), (136) upper scales:', I2, I1)
for bound in (t**fixed*log(t)**Q(max(d, alpha+1), 2), t**adaptive*log(t), I2, I1):
    assert limit(lower/(len(arms)*bound), t, oo) == oo

# (96) and (129) need the integral of M_Z*g over a ball around x to stay above a constant.
# Around a far center the density passes the threshold only on the triangle (length 2w), where M_Z*g <= 1.
assert limit(2*w, ell, oo) == 0
print('failing steps (96), (129): weight around a far center at most', 2*w)

# Added condition: f >= theta*f(x) on a fraction theta of the ball of radius r <= 1 around x.
# If f decreases in |x|, the half of the interval towards 0 lies in |z| <= max(|x|, 1),
# so there f(z) >= min(f(x), f(1)) >= f(1)/f(0)*f(x). The uniform law on [-1, 1] is constant there.
y = symbols('y', nonnegative=True)
theta = Q(1, 2)
for law in (exp(-y**2/2), (1+y**2/4)**Q(-5, 2), 1/(1+y**2)):  # Gaussian, t_4, Cauchy
    assert simplify(-diff(law, y)/law).is_nonnegative
    assert (law.subs(y, 1)/law.subs(y, 0) - theta).is_nonnegative
# Products in two dimensions: a square of side r/sqrt(2) in the disc, density ratio at least theta^2.
theta2 = Q(1, 8)
assert 1/(2*pi) > theta2 and theta**2 > theta2
print('theta for the laws of the experiments, one and two dimensions:', theta, theta2)
# On the islands the set {f >= theta*f(c_j)} within distance 1 of a far center is part of the triangle.
assert limit(base.subs(x, spacing*ell-1), ell, oo) == 0
print('OK')
