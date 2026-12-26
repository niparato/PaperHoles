from sympy import (Rational, diff, exp, integrate, limit, log, oo, pi,
                   simplify, sqrt, symbols)


a = Rational(1, 2)
T = sqrt(3)/2
t, b = symbols('t b', positive=True)
x = symbols('x', real=True)
weight = 1
density = 1/T
assert a > 0 and T > 0 and weight > 0 and density > 0
assert integrate(density, (t, 0, T)) == 1

# Linear forms in independent standard normals for prior, observation, noise.
def cov(v, w):
    return sum(i*j for i, j in zip(v, w))


prior = (a, 0, 0)
X = (0, 1, 0)
Z = (0, 0, 1)
assert cov(X, X) == cov(Z, Z) == 1
assert cov(prior, X) == cov(prior, Z) == cov(X, Z) == 0
psi = 0
assert all(psi*i == 0 for i in X)
g = sqrt(2*t)
assert integrate(g**2, (t, 0, t)) == t**2
noisy = tuple(i+t*j for i, j in zip(prior, Z))
D = cov(noisy, noisy)
assert D == a**2+t**2 and D.subs(t, T) == 1
slope = cov(prior, noisy)/D
residual = tuple(i-slope*j for i, j in zip(prior, noisy))
assert simplify(cov(residual, noisy)) == 0
var = simplify(cov(residual, residual))
assert simplify(var-a**2*t**2/D) == 0
mu = a**2*x/D-b*t*x
error = tuple(mu.subs(x, j)-i for i, j in zip(prior, noisy))
risk = simplify(cov(error, error))
assert simplify(risk-var-b**2*t**2*D) == 0
loss = integrate(weight*density*risk, (t, 0, T)).expand()
assert simplify(loss-(a**2-pi/(12*sqrt(3))+7*b**2/40)) == 0
print('loss:', loss, '; pi term denominator:', simplify(pi/(a**2-loss.subs(b, 0))))

score = (mu-x)/t**2
velocity = simplify(-g**2*score/2)
k = diff(velocity, x)
assert simplify(velocity-x*(t/D+b)) == 0 and limit(k, t, 0) == b
scale = simplify(exp(integrate(k, (t, T, 0))))
assert simplify(scale-a*exp(-b*T)) == 0
V = D.subs(t, T)*scale**2
assert V.is_positive and simplify(V-a**2*exp(-2*b*T)) == 0
print('scale:', scale, 'variance:', V)

# Expected negative log Gaussian density under the true posterior.
def nll(v):
    return (log(2*pi*v)+cov(prior, prior)/v)/2


entropy = nll(a**2)
kl = simplify(nll(V)-entropy)
assert simplify(kl-(exp(sqrt(3)*b)-1-sqrt(3)*b)/2) == 0
assert kl.subs(b, 0) == 0
print('C.1 pp. 17-18: NLL:', simplify(nll(V)), 'entropy:', entropy, 'KL:', kl)
for lhs in (kl, nll(V)):
    gap = limit(lhs-loss, b, oo)
    assert gap == oo
    print('limiting excess over loss:', gap)
print('OK')
