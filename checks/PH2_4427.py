import sympy as s

F = s.Rational
b = F(1, 20)
x0 = b/2
beta = 100/b
eta = 1/(2*beta)
n = 1
print('Theorem 4.1, B.4 p. 24; assumptions p. 23; step p. 26; proof p. 28')
print('b, start, beta, eta, batch:', b, x0, beta, eta, n)
assert 0 < x0 < b and eta > 0
v, u, x, y = s.symbols('v u x y', real=True)
indices = (1, 2)
a = F(1, 4)
p = [s.exp(-i*v) for i in indices]
S = sum(p)
q = (1-a*S)/2
assert s.simplify(a*S + (q+x) + (q-x)) == 1
assert 4*a == 1
mass = [s.integrate(4*u*z, (u, 0, a)) for z in p]
r = sum(mass)
rstar = r.subs(v, 0)
gap = rstar-r
w = [s.simplify(m/r) for m in mass]
loss = [-s.log(z) for z in p]
assert loss == [i*v for i in indices]
assert all(s.simplify(t*S-z) == 0 for t,z in zip(w,p))
print('reward, optimum, weights:', r, rstar, w)
# Tangent bound exp(-z) >= 1-z on the full parameter interval.
smin = sum(1-i*b**2 for i in indices)
cr = F(2,5)
assert 1 < smin <= 2 and 0 < cr <= min(a*smin, 1-2*a)
print('reward density floor', float(cr))
# For eps < b, ceil(b/eps) <= 2*b/eps; otherwise one ball.
assert 2*b <= 1
lo, hi = F(19,100), F(31,100)
dlo, dhi = F(9,10), F(11,10)
assert 0 < lo < (1-2*a)/2-b and (1-a*smin)/2+b < hi < 1
# q' = sum(2*i*x*p_i)/8, q'' = sum((2*i-4*i**2*x**2)*p_i)/8
qx = q.subs(v,x**2)
assert s.simplify(qx.diff(x)-sum(2*i*x*s.exp(-i*x**2) for i in indices)/8)==0
assert s.simplify(qx.diff(x,2)-sum((2*i-4*i**2*x**2)*s.exp(-i*x**2) for i in indices)/8)==0
dq = sum(2*i*b for i in indices)/8
ddq = sum(2*i+4*i**2*b**2 for i in indices)/8
assert dlo < 1-dq and 1+dq < dhi and ddq <= 2
L = 10
assert dhi/lo < L and (dlo/hi)**2 > 1/lo-1  # -log d <= 1/d-1
assert 2/lo+(dhi/lo)**2 <= beta
print('density and derivative bounds:', *map(float,(lo,hi,dlo,dhi)), 'L', L)
grad = [z.subs(v,x**2).diff(x) for z in loss]
for z,g in zip(loss,grad):
    assert g.subs(x,b) <= L and 0 < g.diff(x) <= beta
    assert s.simplify(g**2/z.subs(v,x**2)) >= 1


def mean(values):
    return s.simplify(sum(t*z for t,z in zip(w,values)))


def variance(values):
    return s.simplify(mean([z**2 for z in values])-mean(values)**2)


M = mean(indices)
h = mean(loss)
var_i = variance(indices)
assert s.simplify(var_i-w[0]*w[1]) == 0
assert s.simplify(1-4*var_i-(w[0]-w[1])**2)==0
assert s.simplify(h.diff(v)-M+v*var_i)==0
assert s.simplify(mean([i*y for i in indices])-y*M)==0
gamma = F(2,5)
assert 1-b**2/4 >= gamma*max(indices) > 0 and gamma <= 1
print('gamma',float(gamma),'h derivative lower bound',1-b**2/4)
# z exp(-z) <= 1-exp(-z) <= z. S >= 1 and M >= 1.
assert s.simplify(8*gap-sum(1-z for z in p))==0
assert s.simplify(S*h-sum(z*t for z,t in zip(loss,p)))==0
K = F(sum(indices),8)
assert smin >= 1 and K <= min(indices)
print('B.3 factors',F(1,8),1,'gap upper coefficient',K)
factors = [s.cancel((x-eta*g)/x) for g in grad]
slow = max(factors)
assert 0 < min(factors) <= slow == 1-2*eta < 1
assert s.simplify(variance(grad)/n-4*x**2*var_i/n)==0
assert s.simplify(variance(loss)-v**2*var_i)==0
print('factors', factors, 'loss variance', variance(loss))
# One finite instance of the geometric envelope used for every c > 0.
T = 1000
c = K*x0**2/2
radius = x0*slow**T
upper = K*radius**2
var_upper = radius**4/4
assert upper < c/s.sqrt(n) and var_upper < c**2
probability = int(bool(upper >= c/s.sqrt(n)))  # upper bound on event probability
assert probability < F(1,4)
print('T, threshold, gap upper, probability upper, claimed minimum:', T,c,float(upper),probability,F(1,4))
print('loss sd upper vs positive constant:',float(radius**2/2),c)
# Repair: at the optimum the accepted loss has mean and variance zero, as B.3 with c3 > 0 requires.
assert h.subs(v,0) == 0 and variance(loss).subs(v,0) == 0
# Gaussian warm-up with n_t = N, T -> infinity: Lemma A.1 (p. 21) and the reward formula on p. 22.
sg, ka, N = s.symbols('sigma kappa N', positive=True)
rho = ka**2/(ka**2+sg**2)
limit_var = sg**2/N*rho/(1-rho**2)  # sigma^2/N * sum of rho^(2k-1) over k >= 1
gauss_gap = ka/s.sqrt(sg**2+ka**2)-ka/s.sqrt(sg**2+ka**2+limit_var)
scaled = s.simplify(s.limit(N*gauss_gap,N,s.oo))
assert scaled.is_positive
print('Gaussian warm-up, N times the limiting expected gap tends to:',scaled)
print('OK')
