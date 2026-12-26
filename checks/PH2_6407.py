from itertools import product
from math import ceil, prod, isclose, sqrt
import sympy as s

# Each row is one equally likely draw of (b1,b2).
rows = list(product((-1, 1), repeat=2))
matrices = [s.eye(2) for r in rows]
A = sum(matrices, s.zeros(2))/len(rows)
mean = sum(map(s.Matrix, rows), s.zeros(2, 1))/len(rows)
star = A.inv()*mean
noise = s.Matrix.hstack(*(s.Matrix(r)-M*star for r,M in zip(rows, matrices)))
assert star == s.zeros(2, 1) and noise*s.ones(4, 1) == s.zeros(2, 1)
assert noise*noise.T/len(rows) == s.eye(2)
assert all(abs(z) == 1 for z in noise)  # all Lp norms
for r, M in zip(rows, matrices):
    assert M == A  # no multiplicative noise
    for block in (M, M-A, s.Matrix(r), s.Matrix(r)-mean):
        assert max(map(abs, block)) <= 1
delta = A[0,0]-A[0,1]*A[1,0]/A[1,1]
psi = noise[0,:]-A[0,1]/A[1,1]*noise[1,:]
sigma = psi.dot(psi)/len(rows)
assert sigma == 1 and psi == noise[0,:]
for drift in (delta, A[1,1]):
    assert -drift < 0
    Q = 1/(2*drift)
    rate = 1/(4*Q)
    assert 0 < rate <= drift == 1  # (9) for steps in (0,1]
print('A11 A12 A21 A22:', *A, 'Delta, Q, a_Delta:', delta, Q, rate)

a, b = s.Rational(3,5), s.Rational(19,20)
assert s.S.Half < a < b < 1 and 2*b > 1+a
assert 5 > 4/b and b > 0  # eventual A5 and A7 thresholds
m = s.symbols('m', integer=True, nonnegative=True)
c = 2**(-m-2)  # paper example index m+2
assert s.limit(c, m, s.oo) == 0 and c.subs(m,0) < s.S.Half
print('a, b, 4/b:', a, b, 4/b)

# t = x^(-20). Expand the recurrence through order 1/t.
x, C, v, K = s.symbols('x C v K', positive=True)
d = int(b.q)
h = int(d*b)
beta = C*x**h
factor = (1-delta*beta)**2*(1-x**d)**(-b)
def expand(expr):
    return s.series(expr, x, 0, d+1).removeO().expand()

F = expand(factor)
assert F == 1-2*beta+b*x**d
change = expand(F*v+sigma*beta-v)
limit = s.solve(change.coeff(x,h),v)[0]
previous = limit+K*x**(d-h)*(1-x**d)**(b-1)
residual = expand(F*previous+sigma*beta-limit-K*x**(d-h))
correction = s.solve(residual.coeff(x,d),K)[0]
assert limit == s.S.Half and correction == b/(4*C)
assert residual.subs(K,correction) == 0 and correction.is_positive
print('factor, residual, limit, correction:', F, residual, limit, correction)
B = s.symbols('B', positive=True)
printed = s.solve(v-B*(2*delta*v-sigma),v)[0]
assert printed == B/(2*B-1) and printed.subs(B,s.Rational(1,4)) < 0
print('printed covariance:', printed)

# Independent finite checks: unroll (5), compare (18) and the recurrence.
for n in (16, 1024):
    p = s.log(n)
    k0 = ceil(p**5)
    assert p >= 2 and k0 >= p**(4/b) and n**b >= 1
    steps = [float(c.subs(m,0))*(j+k0)**(-float(b)) for j in range(n+1)]
    fast = [(j+k0)**(-float(a)) for j in range(n+1)]
    assert 0 < steps[0] < .5 and fast[0] <= 1
    for seq in (steps, fast):
        assert all(0 < u < t for t,u in zip(seq,seq[1:]))
    vn = steps[0]
    for j, step in enumerate(steps[1:],1):
        t = j+k0
        vn = (1-step)**2*(t/(t-1))**float(b)*vn+step
    tail = 1
    weights = []
    for step in reversed(steps):
        weights.append(step*tail)
        tail *= 1-step
    ss = sum(w*w for w in weights)
    assert isclose(ss/steps[-1], vn) and isclose(sum(weights),1-tail)
    assert sum(w**3 for w in weights)/ss**1.5 <= max(weights)/sqrt(ss)
    transient = n**float(b/2)*prod(1-float(rate)*u/8 for u in steps)
    assert 0 < transient < n**float(b/2)
    print(n, k0, vn, transient)

cdf = (1+s.erf(1/s.sqrt(2*v)))/2
slope = s.diff(cdf,v).subs(v,limit)
assert slope.is_negative
actual, be, claimed = 1-b, b/2, (3*b-a-2)/2
assert 0 < actual < be and actual < claimed and actual < b
print('CDF derivative:', slope, 'gap exponent:', actual, 'Berry-Esseen:', be)
print('(18) variance exponent vs asserted:', actual, b, '(19) exponent:', claimed)

# Repair: with the target N(0, Sigma_n/beta_n) the error exponents are b/4, (b-a)/2, a/2.
# Each differs from the exponent of (19) by a positive combination of 1-b and 2a-1.
ea, eb = s.symbols('a b', positive=True)
goal = (3*eb-ea-2)/2
gaps = {eb/4: (5*(1-eb)+(2*ea-1))/4, (eb-ea)/2: 1-eb, ea/2: (3*(1-eb)+(2*ea-1))/2}
for exponent, gap in gaps.items():
    assert s.expand(exponent-goal-gap) == 0
    print('repair exponent', exponent, 'minus (19):', gap, 'here', gap.subs({ea:a, eb:b}))
best = goal.subs({ea:s.S.Half, eb:1})
smallest_b = (1+s.S.Half)/2  # A7: 2b > 1+a > 3/2
assert best == s.Rational(1,4) and 1-smallest_b == best
print('best exponent of (19):', best, 'A7 forces b >', smallest_b)
print('OK')
