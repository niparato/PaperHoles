from mpmath import mp, mpf
from sympy import Matrix, Rational, diag, eye, ones, simplify, sqrt, symbols

K = 250000
h = Rational(1, K)
lam = Rational(1, 20)
X = diag(1, 0)
L = Matrix([[K, 0], [1, 0]])
R = diag(h, 0)
m, d = L.shape
n = R.rows
r = X.rank()
assert X.shape == (m, n) and R.cols == d and r < d <= min(m, n)
op = X.norm(2)
assert X.singular_values()[r-1] == op == 1 and X*X.T == X
I = eye(d)
W = X + lam*I
Q = diag(h, 1)
assert Q.det() != 0 and lam > 0


def loss(Y):
    return (Y-X).norm()


def weighted(A):
    B = A-X
    return (B*W*B.T).trace()


Y = L*R.T
gap = loss(Y)-loss(X)
assert gap == h and gap > 0
S = (Y-X)/gap
assert S == Matrix([[0, 0], [1, 0]])
# The reverse triangle inequality and sharpness are tight on (Y,X).
lip = S.norm()
mu = gap/(Y-X).norm()
assert lip == mu == 1 and gap == lip*(Y-X).norm()
chi = lip/mu
eps = Rational(1, 10**4)/(chi*sqrt(op))
radius = lam*eps
A, B = L*Q, R*Q.inv().T
cost = weighted(A)+weighted(B)
assert A*B.T == Y and cost == (1+lam)*h**2 < radius**2
assert L.norm()-X.norm() > radius/sqrt(lam)

P = (R.T*R+lam*I).inv()
T = (L.T*L+lam*I).inv()
U, V = S*R, S.T*L
gamma = (U*P*U.T + V*T*V.T).trace()
a, b = h**2+lam, K**2+1+lam
assert gamma == h**2/a+1/b > 0
eta = gap/gamma
L1, R1 = L-eta*U*P, R-eta*V*T
assert L1 == Matrix([[K, 0], [1-eta*h/a, 0]]) and R1 == diag(h-eta/b, 0)
err = loss(L1*R1.T)
rate = 1-Rational('0.12')/chi**2
bound = sqrt(rate)*Rational('1.5')*radius
assert err**2 > bound**2 > 0

# First equality after (46): same step size on both sides.
lhs = weighted(L1*Q)
rhs = weighted(A-eta*S*B*(B.T*B+lam*I).inv())
assert lhs == (1+lam)*(h*(1-eta*h/a))**2
assert rhs == (1+lam)*(h-eta/(1+lam))**2
assert lhs < 1 < 10**6 < rhs
# Uniform separation for every alignment within the initial radius.
assert radius**2 < lam/4 and 1+lam < 2
assert L1 == diag(1, L1[1, 0])*L and abs(L1[1, 0]) < 1 and radius < 1
assert eta > 10000 and eta/2/(4+lam)-radius > 10**3

# Equal factors, entrywise l1 loss. Cauchy-Schwarz is tight at the all-ones matrix, sharpness 1 at a single entry.
J = ones(m, n)
chi1 = sum(J)/J.norm()
assert chi1 == 2
# One step at L = R = diag(x, y) with loss gap e and the subgradient diag(s, 1).
x, y, e = symbols('x y e', positive=True)
for s in (1, -1):
    G = diag(1/(x**2+lam), 1/(y**2+lam))
    N = diag(s, 1)*diag(x, y)
    den = 2*(N*G*N.T).trace()
    new = diag(x, y)-e/den*N*G
    assert simplify(den-2*x**2/(x**2+lam)-2*y**2/(y**2+lam)) == 0
    assert simplify(new-diag(x*(1-s*e/den/(x**2+lam)), y*(1-e/den/(y**2+lam)))) == 0*I
# The next gap is at most 2*y^2 + |x^2-1|*(y^2/lam)/low + eta^2*x^2/(x^2+lam)^2, where eta <= gap and
# low <= x^2/(x^2+lam). So a gap that starts at most 1/500 stays at most 1/200 < lam, and den > 1 throughout.
start, top = Rational(1, 500), Rational(1, 200)
low = (1-top)/(1-top+lam)
assert 2*low > 1 and top < lam
assert 2*start+top*(start/lam)/low+top**2*(1+top)/(1-top+lam)**2 <= top
# A start that satisfies (15) with Q = I, and its error against the bound after 1000 steps.
u = Rational(1, 10**6)
assert 2*(1+lam)*u**2+2*lam*u**2 <= (radius/chi1)**2 and (1+u)**2-1+u**2 <= start
mp.dps = 60
p, q, lm = 1+mpf(10)**-6, mpf(10)**-6, mpf(1)/20
for _ in range(1000):
    gp, gq = p*p/(p*p+lm), q*q/(q*q+lm)
    et = (abs(p*p-1)+q*q)/(2*(gp+gq))
    p, q = p-et*mp.sign(p*p-1)*p/(p*p+lm), q-et*q/(q*q+lm)
err1000 = mp.sqrt((p*p-1)**2+q**4)
bound1000 = (1-mpf('0.12')/4)**500*mpf('7.5e-6')/2
assert err1000 > 1.5*bound1000 and q > mpf('0.9999e-6')

print('Theorem 5.4, Assumptions 5.1, 5.2, (11), p. 20, A.3.1 p. 17 (46)')
print('K, lambda, chi, epsilon:', K, lam, chi, '10^-4')
print('weight, distance upper bound, radius:', float(1+lam), f'{float(sqrt(cost))*1e6:.5f} x 10^-6', int(radius*10**6), 'x 10^-6')
print('gamma, eta:', gamma, eta)
print('0.12, rate:', float(rate), '1.5 times radius:', float(bound/sqrt(rate))*1e6, 'x 10^-6')
print('error, bound, ratio:', f'{float(err):.10f}', f'{float(bound)*1e6:.5f} x 10^-6', f'{float(err/bound):.2f}')
print('proof:', float(lhs), '< 1,', float(rhs), '> 10^6; eta > 10000')
print('equal factors, l1 loss: chi', chi1, '; gap <=', start, 'at the start stays <=', top, '< lambda')
print('after 1000 steps: error', mp.nstr(err1000, 4), 'bound', mp.nstr(bound1000, 4), '; d = r, lambda = 0: Tong et al. (2021b)')
print('OK')
