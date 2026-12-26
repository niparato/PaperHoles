from sympy import Matrix, Rational as R, diff, eye, hessian, simplify, sqrt, symbols

x, y, z = symbols('x y z', real=True)
f = (x**2 + (y-2)**2)/2
g = sqrt(1+y**2)-1
gamma, rho = 1, R(1, 4)
gp = diff(g, y)
assert hessian(f, (x, y)) == eye(2) and f.subs({x: 0, y: 2}) == 0
assert simplify(diff(gp, y) - (1+y**2)**(-R(3, 2))) == 0
assert (1+y**2-1).is_nonnegative and 0 < gamma < 1/(2*rho)
assert simplify(1-gp**2) == 1/(1+y**2)
# A point mass with sample losses f,g: the seven estimates in A4,A5.
def estimates(F, G):
    H = G.subs(y, z)
    return Matrix([diff(F, x), diff(F, y), diff(G, x), diff(G, y), diff(H, z), G, H])

population = estimates(f, g)
for sample in [estimates(f, g)]:
    noise = sample-population
    assert noise.is_zero_matrix and noise.dot(noise) == 0

p, lam, y1 = 8, R(1, 4), R(3, 4)
eps, c = R(1, 100), R(1, 16)  # largest accuracy, step prefactor
B = 4
assert 0 < eps <= 1 and 0 < c < 1 and 0 <= y1 <= B
# (7): extrema bounding h. Projection can only raise a negative trial;
# projecting to zero cannot increase the upper bound on the increment.
t = symbols('t', nonnegative=True)
upper = t-t**2/2
assert simplify(upper+(t-1)**2/2) == R(1, 2)
hmax = upper.subs(t, 1)
hmin = -B-R(B**2, 2)-1
assert hmin <= 0 <= hmax
lo, hi = lam+c**2*hmin, lam+c**2*hmax
assert 0 < lo <= hi < R(1, 2) and p > 1+2*hi
print('(7) steps', c, 'h', hmin, hmax, 'lambda', lo, hi, 'p/lambda <=', p/lo)
# (8)-(10): worst coefficients over k in [0,1], steps <= c.
assert 1-2*c >= 0 and 1-c*(1+p) >= 0
assert 2-hi*B >= 0 and 2-B+B*hi <= 0
assert diff(f, x).subs(x, 0) == diff(g, x) == 0
print('(8)-(10) y coefficient uses', 1+p, 'box', B)

# Smoothness upper model at the trial point, including the proximal cost.
step = -gp/2
lower = simplify(-(gp*step+step**2/2+step**2/(2*gamma)))
assert simplify(lower-y**2/(4*(1+y**2))) == 0
assert diff(lower, y).subs(y, t).simplify().is_nonnegative
# For s >= 0, 0 <= g'(s) <= s, so y=s+g'(s) <= 2s.
assert gp.subs(y, t).is_nonnegative and (sqrt(1+t**2)**2-1).is_nonnegative
cut = R(1, 2)
stationarity = -diff(f, y).subs(y, cut)-hi*cut/2
qmin = lower.subs(y, cut)
violation = qmin-eps
assert stationarity >= 1 and violation >= 4*eps
avg = min(1, violation**2)/2  # (T-1)/T >= 1/2
budget = 2*eps**2
assert avg > budget
print('(13a,b) epsilon', eps, 'stationarity >=', stationarity, 'q >=', qmin,
      'violation >=', violation/eps, 'epsilon; sum, budget, excess in epsilon^2:',
      avg/eps**2, budget/eps**2, (avg-budget)/eps**2)

C = symbols('C', positive=True)
M = lam+C**2*hmax
a = 2/(M+2)
assert simplify(2-a-M*a/2) == 1
assert lower.subs(y, a).is_positive

# (123) p. 26 with no active projection; k is the value of nabla_lambda K, (234a) gives lambda_+^r(v^r) = target.
l0, mu, tau, h, k = symbols('l0 mu tau h k', positive=True)
undamped = l0+tau*h  # lambda_+^r in (7b)
damped = (1-mu)*l0+mu*undamped  # lambda^{r+1} in (7c)
target = l0+tau*k
assert simplify(damped-target-tau*(mu*h-k)) == 0
assert simplify(undamped-target-tau*(h-k)) == 0
assert simplify((damped-target).subs(h, k)+tau*(1-mu)*k) == 0  # nonzero for mu < 1
# (122) with mu kept: for U = lambda_+^r-lambda^r and V = lambda_+^r(v^r)-lambda^r, U^2 >= V^2/2-(U-V)^2,
# so -mu/(2 tau) U^2 <= -mu/(4 tau) V^2+mu/(2 tau) (U-V)^2.
U, V = symbols('U V', real=True)
assert simplify(U**2-V**2/2+(U-V)**2-2*(U-V/2)**2) == 0

# Algorithm 1 on the example in floating point (x and its anchor stay 0); both sides of (123) at r = T.
def root(F):  # zero of an increasing function on [-5,5]
    left, right = -5.0, 5.0
    for _ in range(60):
        mid = (left+right)/2
        left, right = (mid, right) if F(mid) < 0 else (left, mid)
    return mid

def val(v):
    return (1+v*v)**0.5-1

def slope(v):
    return v/(1+v*v)**0.5

def prox(v):  # minimizer s in the envelope: s+g'(s) = v
    return root(lambda s: s+slope(s)-v)

def gap(v):  # q(v)
    s = prox(v)
    return val(v)-val(s)-(s-v)**2/2

T, st, e = 10**5, float(c)/(10**5)**0.5, float(eps)
yr, zr, yh, lr, hr = float(y1), 0.0, 0.0, float(lam), 0.0
for r in range(1, T+1):
    hr = (1-st)*hr+st*(val(yr)-val(zr)-(zr-yr)**2/2-e)
    lnew = (1-st)*lr+st*max(0.0, lr+st*hr)
    if r == T:
        break
    zr, yr = zr-st*(slope(zr)+zr-yr), yr-st*(yr-2+lnew*(slope(yr)+zr-yr)+p*(yr-yh))
    yh += st*(yr-yh)
    lr = lnew
u = root(lambda v: v-2+lr*(slope(v)-slope(prox(v)))+p*(v-yh))  # (15)
kr = gap(u)-e
ratio = (lnew-max(0.0, lr+st*kr))**2/(st*(hr-kr))**2
assert hr > 0 and kr > 0 and ratio > 4000
print('(123) p. 26: epsilon 1/100, T = 10^5, r = T: h %.4f k %.4f left/right %.0f > 4000' % (hr, kr, ratio))

# (206) p. 38 at r = 1, where z = 0 is not the minimizer s: it omits the error of z and fails.
# (6),(15): the derivative of the quadratic part is nonpositive at u.
quad = f+p*y**2/2
umax = -diff(quad, y).subs(y, 0)/diff(quad, y, 2)
dmax = umax**2/4
surrogate = (g-g.subs(y, z)-(z-y)**2/(2*gamma)).subs({y: y1, z: 0})
assert surrogate < 0 and umax > 0
lhs_root = lower.subs(y, y1)-eps
rhs = 2*(surrogate-dmax)**2+2*dmax**2
assert lhs_root > 0 and lhs_root**2 > rhs
# (48): v -> g(v)+(v-y)^2/2 has second derivative <= 2 and minimizer s, so the omitted error is <= (z-s)^2.
z0, s0 = 0.0, prox(float(y1))
error = gap(float(y1))-float(surrogate)
assert 0 < error <= (z0-s0)**2
print('(206) p. 38, r = 1: LHS >=', lhs_root**2, 'RHS <=', rhs, 'omitted error %.4f' % error)

# Repair: f = (x^2+(y-4)^2)/2, gamma = 1 and the Huber function; (8)-(12) do not move x = 0, y = 4, z = 3.
def huber(v):
    return v**2/2 if abs(v) <= 1 else abs(v)-R(1, 2)

def dhuber(v):
    return v if abs(v) <= 1 else v/abs(v)

ls, ps = symbols('lambda_s p_s', nonnegative=True)
y4, z3 = R(4), R(3)
assert dhuber(z3)+(z3-y4) == 0  # (8); z = 3 is also the minimizer in the envelope
assert (y4-4)+ls*(dhuber(y4)+z3-y4)+ps*(y4-y4) == 0  # (9); g has no x, so (11) is 0 at x = 0
qfix = huber(y4)-huber(z3)-(z3-y4)**2/2
assert qfix == R(1, 2)
# (13b) is (T-1)/T*(q-epsilon)^2 >= (q-epsilon)^2/2; it falls in epsilon, so epsilon = 1/5 settles all smaller values.
assert (qfix-R(1, 5))**2/2 > R(1, 5)**2
# q >= 0 with an Lq-Lipschitz gradient: 0 <= q(v-q'/Lq) <= q-q'^2/(2 Lq), so q'^2 <= 2 Lq q.
Lq, d = symbols('Lq d', positive=True)
assert simplify(-d*(d/Lq)+Lq*(d/Lq)**2/2+d**2/(2*Lq)) == 0
print('Repair: fixed start with q =', qfix)
print('OK')
