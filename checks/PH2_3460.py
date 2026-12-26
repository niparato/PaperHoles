from fractions import Fraction as F
from math import ceil, log
import sympy as s

print('Theorem 4.5 p. 6; Lemma 4.4; Assumptions 2.1, 2.2; Theorem 3.4 p. 5; proof p. 19')
u, theta, eta = s.symbols('u theta eta', real=True)
h = (theta - 1)**2 / 2
opt, = s.solve(h.diff(theta), theta)
L = mu = h.diff(theta, 2)
assert L == 1 and opt.is_polynomial(u)
assert h.subs(theta, 0) - h.subs(theta, opt) == s.Rational(1, 2)
omega, M = 2, abs(opt)
assert omega > 1 and M == 1


def mean(p):
    return sum(a / (k+1) for (k,), a in s.Poly(p, u).terms() if k % 2 == 0)


# Exact uniform moments and the first SGD step on a finite basis.
n = 6
x = s.Matrix([s.legendre(j, u) for j in range(n)])
b = s.eye(n)[:, 0]
assert x.dot(b) == opt and h.subs(theta, x.dot(b)) == 0
assert all(s.degree(p, u) == j and p.subs(u, 1) == 1 for j, p in enumerate(x))
H = (x*x.T).applyfunc(mean)
assert H == s.diag(*[s.Rational(1, 2*j+1) for j in range(n)]) and H.is_positive_definite
A = s.eye(n) - eta*x*x.T
assert A.applyfunc(mean) == s.eye(n) - eta*H
e1 = -b - eta*x*h.diff(theta).subs(theta, 0)
assert e1 == -A*b and e1[-1] == eta*x[-1]
S1 = (e1*e1.T).applyfunc(mean)
assert S1 == ((1-eta)**2*b*b.T + eta**2*(H-b*b.T)).applyfunc(s.expand)
assert mean(e1[-1]**2)*H[-1,-1] == eta**2*H[-1,-1]**2
v = s.Matrix([0]*(n//2)+[1/s.sqrt(n//2)]*(n//2))
Y = v.dot(x)
assert v.dot(v) == 1 and mean(Y**2) <= s.Rational(1,n)
assert mean(Y**4) >= s.Rational(1,256)
assert s.expand(mean(v.dot(A*v)**2) - (1-2*eta*mean(Y**2)+eta**2*mean(Y**4))) == 0
print('H diagonal:', list(H.diagonal()), 'first last-coordinate moment:', S1[-1,-1])

# Evaluate the uniform bounds without expanding high-degree polynomials.
q = 65536
assert q % 2 == 0
mass = F(1, 2)*2
assert mass == 1
# Legendre integral 2/(2j+1), endpoint values all one.
diag = [F(2, 2*j+1)/2 for j in range(q)]
c, C = min(diag), sum(1 for _ in diag)
assert F(1, 2*q) <= c <= F(1,q) and C == q
m = q//2
assert max(diag[m:]) <= F(1,q)
width = F(1, 2*q*q)
assert 1-(q-1)**2*width >= F(1,2)
y4 = m**2 * F(1,2)**4
prob = width/2
fourth = y4*prob
cut = 2/fourth
rate = 4*cut
print('Y^4 >= q^2 /', q*q/y4, 'fourth moment >=', fourth, 'step cutoff numerator', cut, 'rate', rate)
assert cut == 512 and rate == 2048
small, middle = F(1,q*q), cut/q
prefactor = F(1,8*q**6)
assert small <= middle < 2 and max(small, middle*c) <= F(1,2)
assert min(F(1,2), small**2*c**2/2, middle**2*c**2/8) >= prefactor
assert 4*max(small, middle*c) <= rate/q**2
assert middle*fourth >= F(2,q) and 1-2*max(diag[m:]) >= F(1,2)
# T = q^2 log_2(q). Since log(2) > 2/3, exp(-a) > 2^(-3a/2).
k = q.bit_length()-1
assert 2**k == q
T = q*q*k
power = 3+6*k+ceil(F(3,2)*rate*T/q**2)
assert prefactor == F(1,2**(3+6*k)) and F(1,2**power) > F(1,omega**q)
print('q =', q, 'T =', T, 'R_T > 2^-', power, '> 2^-', q)
log_target = q*log(omega)
necessary = q*q/rate*(log_target+log(prefactor))
proof = q*q*(log(float(b.norm()))+log(q))
sufficient = ceil(float(C*L/(c*mu))*(log(float(2*C*L*b.dot(b)))+log_target))
assert proof < T < necessary < sufficient
print('p. 19 expression:', proof, 'necessary lower bound:', necessary, 'Theorem 3.4 count:', sufficient)
print('OK')
