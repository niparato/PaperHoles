from sympy import Matrix, Rational, diff, exp, lambdify, limit, log, oo, simplify, sqrt, symbols

print('Theorem 3.6, Assumptions 3.1, 3.2, 3.3, 3.4, 3.5')
u, v, r = symbols('u v r', real=True)
T = symbols('T', integer=True, positive=True)
K = H = E = weight = c = 1
x0 = Matrix([2, 0])
delta = 2
eta = 1/sqrt(2*T)
beta = 1-c*eta
assert K == H == weight and E >= 1 and delta > 0 and c > 0
assert eta.is_positive and c*eta.subs(T, 1) < 1 and diff(eta, T).is_negative
signs = (1, 1, -1, -1)
q = [Rational(1, len(signs)) for s in signs]
mult = [(max(q)/a)**r for a in q]
mass = [a*b for a, b in zip(q, mult)]
assert all(b == 1 for b in mult) and sum(mass) == 1
prob = [a/sum(mass) for a in mass]
rate = lambda t: 0
VT = T*weight*abs(rate(0)-rate(-1))
loss = [log(1+exp(u))/8+s*v for s in signs]
f = weight*sum(a*b for a, b in zip(prob, loss))
Lr = abs(diff(f, r))
assert Lr == VT == 0 and f.is_positive and limit(f, u, -oo) == 0

def grad(h):
    return Matrix([diff(h, u), diff(h, v)])

p = grad(f)[0]
G = limit(p, u, oo)
p0 = p.subs(u, 0)
L = diff(p, u).subs(u, 0)
assert grad(f)[1] == 0 and p.is_positive and simplify(G-p).is_positive
assert simplify(diff(p, u)-p*(1-8*p)) == 0
assert simplify(L-diff(p, u)-8*(p-p0)**2) == 0
assert L > 0 and G > 0
print('f =', f, 'Lr =', Lr, 'VT =', VT, 'G =', G, 'L =', L, 'p(0) =', p0)

gamma, kappa = Rational(1, 2), 1
assert 0 < gamma <= 1 and kappa > 0 and G < 1-gamma
mean_noise = Matrix.zeros(2, 1)
variance = 0
for a, h, s in zip(prob, loss, signs):
    g = grad(h)
    noise = g-grad(f)
    assert noise == Matrix([0, s])
    mean_noise += a*noise
    variance += a*noise.dot(noise)
    m = beta*Matrix.zeros(2, 1)+(1-beta)*g
    assert m == eta*g
    norm = sqrt(m.dot(m))
    cosine = grad(f).dot(m)/(p*norm)
    assert simplify(cosine-p/sqrt(1+p**2)) == 0 and (p**2).is_positive
    step = -eta*m/(norm+delta)
    assert simplify(step[0]+eta**2*p/(delta+eta*sqrt(1+p**2))) == 0
    actual = eta*norm/(norm+delta)
    eq11 = eta*norm/norm
    assert simplify(eq11-actual).is_positive
assert mean_noise == Matrix.zeros(2, 1) and variance == 1
print('variance =', variance, 'cosine =', simplify(cosine))
print('(11), p. 13: claimed and actual lengths at T=1, x0:',
      eq11.subs(T, 1).evalf(), actual.subs({T: 1, u: x0[0]}).evalf())

# Uniform path bound: replace p by G and the denominator by delta.
fall = simplify(T*eta**2*G/delta)
low = x0[0]-fall
assert low > 0 and diff(p, u).subs(u, 0) > 0
floor = p0**2
scale = (1+VT)/sqrt(T)
assert limit(scale, T, oo) == 0 and limit(floor/scale, T, oo) == oo
print('step coefficient', G/delta, 'total decrease <=', fall, 'u >=', low,
      'squared gradient >', floor)
A = sum(1-beta**i for i in range(1, E+1))/E
assert simplify(A-eta) == 0
alpha = symbols('alpha', positive=True)
D0 = A-alpha/2
D1 = E*H**2*L/(2*D0)
base = simplify((D1*eta).subs(alpha, 0))
# Multiply by D0, assumed positive, to check the strict inequality.
assert simplify((D1*eta-base)*D0).is_positive and base > 0
assert limit(base/scale, T, oo) == oo
print('A (p. 14) =', A, '(21)-(22), p. 15: D1 eta >', base)

# Repair, eta = eta0 T^(-1/4): n is the length of a momentum, d any fixed delta > 0.
n, d, eta0 = symbols('n d eta0', positive=True)
gap = simplify(n/d-n/(n+d))
assert simplify(n**2/d**2-gap).is_positive
new = eta0/T**Rational(1, 4)
rates = [simplify(sqrt(T)*h) for h in (1/(new**2*T), new**2)]
assert rates == [eta0**-2, eta0**2]
print('Repair, Lemma A.3 (p. 11): |m/d-m/(|m|+d)| =', gap, 'with n = |m|')
print('sqrt(T) times 1/(eta^2 T) and eta^2:', rates)
# The same example with eta0 = 1/2. Here E|g_t|^2 <= M2, so smoothness and Young's inequality
# bound the average of p(u_t)^2 by 2 delta (f(x_0)/(eta^2 T)+C eta^2).
M2 = G**2+variance
C = M2**2/(2*delta**3)+L*M2/(2*delta**2)
value = lambdify(u, p, 'math')
for N in (100, 10000):
    h, z, total = N**-0.25/2, float(x0[0]), 0.0
    for t in range(N):
        pt = value(z)
        total += pt**2
        z -= h**2*pt/(delta+h*(1+pt**2)**0.5)
    bound = float(2*delta*(f.subs(u, x0[0])/(h**2*N)+C*h**2))
    assert total/N <= bound
    print('T =', N, 'average squared gradient', total/N, '<=', bound)
print('OK')
