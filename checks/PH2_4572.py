from sympy import (Rational as Q, symbols, exp, sqrt, log, pi, integrate,
                   oo, limit, simplify, factorial)

alpha, delta = Q(1, 5), Q(1, 20)
g, h, rho = Q(1, 100), Q(1, 10000), Q(1, 100)
assert 0 < alpha < 1 and 0 < delta < 1 and g > 0 and h > 0 and 0 < rho < 1
T, t, C, D = symbols('T t C2 D', positive=True)
gamma, eta = g/sqrt(t), h/t
print('Eq. (13), (15); Appendix A.4 p. 14 (28)')
print('alpha, delta, gamma0, eta0, rho:', *(float(a) for a in (alpha, delta, g, h, rho)))

# The normal CDF transforms X to a uniform variable.
cuts = [0, Q(1, 4), Q(3, 4), 1]
mass = dict(zip((-1, 0, 1), [b-a for a, b in zip(cuts, cuts[1:])]))
p = mass[0]
assert sum(mass.values()) == 1 and min(mass.values()) > 0 and p == Q(1, 2)
V = 1
# In CDF coordinates the joint density for each label is a bin
# indicator. Integrate its absolute change over the three bins.
def joint(time, u, y):
    i = y+1
    return int(bool(cuts[i] <= u < cuts[i+1]))


tv = sum((b-a)*abs(joint(t, (a+b)/2, y)-joint(t+1, (a+b)/2, y))
         for a, b in zip(cuts, cuts[1:]) for y in mass)/2
assert T*tv <= V and limit(V/T, T, oo) == 0
x, tau = symbols('x tau', real=True)
a = exp(-tau/2)
variance = simplify(a**2 + (1-a**2))
density = exp(-x**2/(2*variance))/sqrt(2*pi*variance)
score = simplify(density.diff(x)/density)
net = ref = predictor = 0
ref = (1-rho)*ref + rho*net
weight = exp(0)/exp(0)
discrepancy = weight*abs(net-ref)
scale = exp(-discrepancy)
eps = sqrt(integrate((score-net)**2*density, (x, -oo, oo)))
assert 0 <= discrepancy <= 1 and scale == 1 and score == -x and eps == 1
print('masses, TV, score, RMS, scale:', mass, tv, score, eps, scale)

# Divide (13) by gamma_t. Check both signed increments on all
# regions determined by the three possible residuals, including ties.
b = alpha/2
for sign in (1, -1):
    q = mass[sign]
    for r in (-2, -1, Q(-1, 2), 0, Q(1, 2), 1, 2):
        for y in mass:
            z = (y-predictor)/scale
            step = (int(bool(z > r))-b if sign == 1 else - (int(bool(z < -r))-b))
            inc = sign*step
            assert inc >= -b
            if r < 1:
                assert inc >= int(y == sign)-b
    drift = q-b
    rate = 1/g
    vmax = simplify(rate*sqrt(t)*gamma)
    assert vmax <= 1 and -drift+vmax/8 < 0
margin = Q(99, 100)
assert 1-b*g > margin
k = rate*margin
# Sum <= first term + integral from 1 to infinity.
u = symbols('u', positive=True)
factor = simplify(1 + integrate(2*u*exp(-k*(u-1)), (u, 1, oo)))
# A finite positive partial sum bounds exp(k) from below.
exit_bound = 2*factor/sum(k**j/factorial(j) for j in range(201))
cap = Q(21, 10)*10**(-Q(43))
assert exit_bound < cap
print('tail target, drift, margin, rate, k:', float(b), float(drift), float(margin), rate, k)
print('exit <=', exit_bound.evalf(), '< 2.1 x 10^{-43}')

# On no exit, every visit to A is covered. For N >= T/4,
# bound (28) at the smallest allowed count.
N = p*T/2
# At the smallest nonnegative signed endpoints, the interval
# is a singleton. All no-exit intervals contain it.
central = [y for y in mass if joint(t, Q(1, 2), y)]
assert len(central) == 1
miss = int((central[0]-predictor)/scale != 0)
assert miss == 0
lhs = abs(N*miss/N-alpha)
rhs15 = C*(eps+V/T)/sqrt(T*p) + sqrt(2*log(2/delta)/(T*p))
rhs28 = D*(eps+V/T)/sqrt(N)
assert simplify(rhs15-(sqrt(2)*C*(1+1/T)+2*sqrt(log(40)))/sqrt(T)) == 0
assert simplify(rhs28-2*D*(1+1/T)/sqrt(T)) == 0
for rhs in (rhs15, rhs28):
    assert limit(lhs-rhs, T, oo) == alpha > 0
empty = (1-p)**T
chernoff = exp(-p*T/8)
assert limit(1-cap-chernoff, T, oo) > delta
assert limit(1-cap-empty, T, oo) > delta
print('empty, Chernoff:', empty, chernoff)
print('gap:', float(lhs), 'RHS (15), (28) upper bound:', rhs15, rhs28)
# Complement of A. r_t grows only from below 1, so without a crossing
# 0 <= r_t <= top. With 1/gamma_t = sqrt(t)/g, sum (13) by parts.
top = 1+(1-b)*g
n = 6
r = symbols('r1:8')
w = [sqrt(j)-sqrt(j-1) for j in range(1, n+1)]
total = sum(sqrt(j)*(r[j]-r[j-1]) for j in range(1, n+1))
parts = sqrt(n)*r[n]-sum(w[j]*r[j] for j in range(n))
assert simplify(total-parts) == 0
assert simplify(sum(w)-sqrt(n)) == 0 and all(bool(c > 0) for c in w)
# Both terms of parts/g lie in [0, top sqrt(T)/g]. Add the two signs.
gap = 2*top/(g*sqrt(T))
outside = limit((alpha-gap)/(1-p), T, oo)
assert outside == limit((alpha+gap)/(1-p), T, oo) == 2*alpha > alpha
print('endpoint cap, distance from alpha, miss rate off A:',
      float(top), str(float(2*top/g))+'/sqrt(T)', float(outside))

# If the miss e (mean m) is independent of a visit (mean s), the
# increment (visit-s)(e-alpha) has mean zero.
s, m = symbols('s m')
mean = sum((i-s)*(e-alpha)*(s if i else 1-s)*(m if e else 1-m)
           for i in (0, 1) for e in (0, 1))
assert simplify(mean) == 0
print('OK')
