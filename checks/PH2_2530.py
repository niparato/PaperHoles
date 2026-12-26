from fractions import Fraction as F
from mpmath import mp

mp.dps = 80
log3 = mp.log(3)
h = mp.mpf('0.5')
b = mp.mpf(4)/5
beta = h
L = 1
M = 8
sigma = 1
c = mp.root(log3/(L**3+beta*L**2), 3)
slopes = [F(1, 2), F(1, 2), -1]
assert sum(slopes) == 0 and max(map(abs, slopes)) <= L
print('Theorem 10 p. 12; Lemma 15 p. 17; Corollary 16 p. 18; Lemmas 25, 27 pp. 27, 29')
print('Corollaries 12, 14 pp. 15, 17; Table 1 p. 4')


def root(f):
    lo, hi = mp.mpf(0), mp.mpf(1)
    assert f(lo) <= 0 < f(hi)
    for _ in range(230):
        mid = (lo+hi)/2
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


# Limiting residual from the two coordinates of the softmax.
k = mp.sqrt(12)
d = mp.sqrt(c**3/8)
assert mp.almosteq(d, mp.sqrt(log3/12))
D = 1+k*k/4
assert mp.almosteq(D, 4) and mp.almosteq(k*d/4, mp.sqrt(log3)/4)

def q(s):
    return root(lambda r: D*r+b*mp.expm1(r)-s*k*d/4)

prefactor = k*mp.sqrt(8/c)/16
assert mp.almosteq(prefactor, mp.sqrt(96/c)/16)
coef = prefactor*(q(h)-q(1)/2)
assert coef > 0
print('12, 16, 96; limit', mp.nstr(coef, 6), '=', mp.nstr(coef*10**5, 6), 'x 10^-5')

for power in (24, 30):
    T = 10**power
    n = T//4
    eta = c/mp.root(T, 3)
    a = eta*n*beta
    assert 4*n == T and eta > 0 and a > 12
    v = mp.matrix([mp.sqrt(1-12/a), k/mp.sqrt(a)])
    u = mp.matrix([b/(a-12), h])
    w = 1-sum(u)
    assert min(u) > 0 and w > 0 and mp.almosteq(mp.norm(v), 1)
    g = mp.matrix([mp.log(x/w) for x in u])
    H = beta*v*v.T
    eig = mp.eigsy(H, eigvals_only=True)
    assert abs(eig[0]) < mp.eps and mp.almosteq(eig[1], beta)
    # The constant Hessian has zero directional derivative. The linear losses have zero Hessian.
    assert mp.sqrt(2)*beta+mp.norm(g)/(eta*n) < L
    assert beta+mp.norm(g)/(eta*n) < 1
    A = mp.diag([1/x for x in u])+mp.ones(2)/w
    assert min(mp.eigsy(A, eigvals_only=True)) >= sigma
    # Third derivative of log-sum-exp is a third central moment of values in [-1,1].
    assert (1-(-1))**3 <= M
    B = eta*n*H
    norm = mp.norm(A*mp.inverse(A+B)*mp.matrix([0, 1]))
    assert norm > 10**6 > 1
    gap = sum(x*mp.log(x) for x in [*u,w])+log3
    assert 0 < gap < log3
    bound = gap/eta+(M*L**3+beta*L**2/sigma**2)*eta**2*T
    cor = mp.root(log3**2*(L**3+beta*L**2)*T, 3)
    assert mp.almosteq(cor, log3/eta)

    def play(s):
        def point(r):
            z = g+r*v-mp.matrix([0, eta*s])
            weights = mp.matrix([mp.exp(t) for t in z])
            return weights/(1+sum(weights))
        r = root(lambda t: t+a*mp.fdot(v, point(t)-u)) if s else 0
        x = point(r)
        assert min(x) > 0 and sum(x) < 1
        grad = mp.matrix([mp.log(t/(1-sum(x))) for t in x])
        assert mp.norm(grad-g+B*(x-u)+mp.matrix([0, eta*s])) < mp.mpf('1e-55')
        if not s:
            assert mp.norm(x-u) < 100*mp.eps
        return x[1]

    ys = [play(s) for s in (0, h, 1, 0)]
    cycle = sum(mp.mpf(m.numerator)/m.denominator*(ys[i]+ys[i+1]-2*u[1]) for i,m in enumerate(slopes))
    assert mp.almosteq(cycle, ys[1]-(ys[0]+ys[2])/2)
    phase = n*cycle
    assert abs(phase/mp.root(T,3)**2/coef-1) < mp.mpf('1e-6')
    assert phase > max(bound,cor)
    print('T = 10^'+str(power), 'norm', mp.nstr(norm, 6), 'phase two', mp.nstr(phase, 12), 'bounds before O constants', mp.nstr(bound, 10), mp.nstr(cor, 10))

# Self-concordance of the ball regularizer -log(1-|x|^2). With r = 1-|x|^2, P = 2|k|^2/r and Q = 2x.k/r the
# second and third derivatives along k are P+Q^2 and 3PQ+2Q^3. The identity holds at more points than its
# degrees in P and Q (3 and 6), hence always, and gives |third| <= 2*second^(3/2) for P >= 0.
for P in range(5):
    for Q in range(8):
        assert 4*(P+Q*Q)**3-(3*P*Q+2*Q**3)**2 == 4*P**3+3*P*P*Q*Q

# Entropy along e_1 at x = (t, 1/2): |third|/(2*second^(3/2)) grows like 1/(2*sqrt(t)), so no constant works.
ratios = []
for j in (4, 8):
    t = mp.mpf(10)**-j
    ratios.append((1/t**2-1/(h-t)**2)/(2*(1/t+1/(h-t))**mp.mpf('1.5')))
    assert ratios[-1] > mp.mpf('0.4')/mp.sqrt(t)
print('entropy, self-concordance ratio at x_1 = 1e-4 and 1e-8:', *[mp.nstr(x, 5) for x in ratios])
print('OK')
