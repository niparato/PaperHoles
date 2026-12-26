import sympy as s

q, t, x = s.symbols('q t x', positive=True)
F = 1/(1+s.exp(-t))
tail_ratio = (1+ s.exp(t))/(1+s.exp(t+x))
h = s.exp(-x)
for k in range(4):
    assert s.simplify(s.limit(s.diff(tail_ratio,x,k), t, s.oo)-s.diff(h,x,k)) == 0
m1 = s.integrate(x, (x,0,1))
m2 = s.integrate(x*x, (x,0,1))
assert m2 > 0 and m2 > m1*m1
theta = s.symbols('theta', real=True)
prob = (1-F).subs(t, s.log((1-q)/q)+theta*x).simplify()
keep = q+(1-q)*prob
retention = s.factor(keep.subs(theta, 0))
rho = q/retention
# Differentiate (7) before taking the retained-sample average.
for y in (0, 1):
    term = y*s.log(prob)+(1-y)*s.log(q*(1-prob))
    first = s.diff(term, theta).subs(theta, 0)
    correction = s.diff(keep, theta).subs(theta, 0)/retention
    assert s.simplify(first-(q-y)*x) == 0
    assert s.simplify(correction+(1-q)**2*rho*x) == 0
    assert s.simplify(first-correction-(rho-y)*x) == 0
    assert s.simplify(s.diff(term, theta, 2).subs(theta, 0)+q*(1-q)*x**2) == 0
c = s.limit((1-q)**2*q/q, q, 0, dir='+')
V = m2-c*m1**2
# At theta=0, Y and X are independent even after retention.
B = s.limit(retention/q*rho*(1-rho)*m2, q, 0, dir='+')
# Hessian of the printed criterion: likelihood terms plus empirical normalizer.
second = s.diff(keep, theta, 2).subs(theta, 0)/retention
H = s.limit(retention/q*(q*(1-q)*m2 + second*m2/x**2 - (correction*m1/x)**2), q, 0, dir='+')
actual = s.factor(B/H**2)
predicted = 1/V
gap = predicted-actual
assert c == 1 and V > 0 and B > 0 and H > 0 and B != V and actual != predicted
# Logistic Bernoulli probability is smooth and strictly inside (0,1), so the
# square-root probability map is differentiable at every finite threshold.
p = 1-F
assert s.simplify(s.diff(p,t) + p*(1-p)) == 0
# Differentiate the limiting criterion and check its stationary point.
# At truth 1 the retained X density is proportional to w, not uniform.
assert all(-2 < truth < 2 for truth in (0, 1))
n = s.symbols('n', positive=True)
assert s.limit(n*n**(-s.S.Half), n, s.oo) == s.oo

def integral(expr):
    return s.integrate(s.expand(expr), (x, 0, 1))

w = s.limit(keep.subs(theta, 1)/q, q, 0)
dw = s.limit(s.diff(keep, theta).subs(theta, 1)/q, q, 0)
assert s.simplify(w-1-h) == 0 and s.simplify(dw+x*h) == 0
lhs = integral(x**2*h)
positive_moment = integral(x*h)
rhs = c*positive_moment**2
assert lhs == 2-5/s.E and rhs == (1-2/s.E)**2 and lhs > rhs
score = -positive_moment/integral(w)-integral(w*dw)/integral(w**2)
assert score < 0
print('condition at 1:', lhs, '>', rhs)
print(f'score at 1: {float(score):.7f}')
# Normalizer at truth 0, divided by q: the proof uses alpha/q = 1 instead.
assert s.limit(retention/q, q, 0) == 2
# c = 0 at truth 1: alpha = 1/2 and 1-F(tau_n) = q = n**(-1/4).
# With J = 1-(1-alpha)F and dF = F', the mean of the summed score is
# n(1-alpha)(E[J]E[J dF X]-E[J^2]E[dF X])/E[J^2], up to o(sqrt(nq)).
half = s.Rational(1, 2)
p1 = sum(q**j*s.diff(prob.subs(theta, 1), q, j).subs(q, 0)/s.factorial(j) for j in (1, 2))
J, dF = half+(1-half)*p1, p1*(1-p1)
top = s.expand(integral(J)*integral(J*dF*x)-integral(J**2)*integral(dF*x))
cov = integral(x*h**2)-integral(h)*integral(x*h)
assert s.simplify(top.coeff(q, 0)) == 0 and s.simplify(top.coeff(q, 1)) == 0
assert s.simplify(top.coeff(q, 2)/half**2-cov) == 0 and cov < 0
rate = n**(-s.Rational(1, 4))
assert s.limit(half**2*rate/half, n, s.oo) == 0 and s.limit(n*rate, n, s.oo) == s.oo
assert s.limit(half*n*rate**2/s.sqrt(n*rate), n, s.oo) == s.oo
print(f'covariance at 1: {float(cov):.4f}')
I = (1-s.exp(-theta))/theta
objective = -theta*m1*s.limit(rho,q,0) - s.log(1+I)
assert s.limit(s.diff(objective, theta), theta, 0) == 0
# Its curvature is minus the variance of the non-degenerate mixture of an
# atom at zero and the exponentially tilted uniform distribution.
for name, value in [('m1',m1),('m2',m2),('c',c),('V',V),('score variance',B),('negative Hessian',H),('actual variance',actual),('claimed variance',predicted),('difference',gap),('condition right side',m1**2)]:
    print(f'{name}: {value} = {float(value):.2f}')
print('OK')
