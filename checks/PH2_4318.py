from fractions import Fraction as F
from math import cos, exp, isqrt, log, pi, prod, sin

phi = 4
lo, hi = F(1, 100), F(1, 2)
T = (0, 1, 65)
budget = 66
assert T[0] == 0 and T[-1] == budget - 1 and 0 < lo < hi and phi > 2
# Diagonal entries from the coefficients of x^2 and y^2, one sample.
sample = tuple(2*c for c in (F(1, 2), F(1)))
H = sample
lower, upper = min(H), max(H)
sigma = 0
assert all(0 < lower <= d <= upper for d in sample)


def rate(a, minimum=lo):
    return minimum + (hi-minimum)*2*a/(2*phi+(2-phi)*a)


rates = []
for k, (start, stop) in enumerate(zip(T, T[1:]), 1):
    n = stop-start
    assert n > 0
    angles = [(2*j-1)*pi/(2*n) for j in range(1, n+1)]
    for theta in angles:
        c = 0 if n == 1 else cos(theta+(k-1)*pi)
        eta = rate(1+c)
        assert lo <= eta <= hi and all(0 < eta*d < 1 for d in H)
        rates.append(eta)

W = {1: (F(75, 62), 0)}
for t, eta in enumerate(rates, 1):
    noise = [(d-s)*w for d, s, w in zip(H, sample, W[t])]
    assert all(v == 0 for v in noise) and all(sigma**2*d >= 0 for d in H)
    W[t+1] = tuple((1-eta*s)*w for s, w in zip(sample, W[t]))
assert W[2] == (1, 0)
print('T, budget, length, angle denominator:', T, budget, n, 2*n)
print('min, first rate, initial x:', float(lo), rates[0], W[1][0])
r = 4
t = T[1]+r
assert T[1] < t <= T[2]
tau = 4*lower*(hi-lo)*(1+cos(angles[r-1]))*n/((phi-2)*pi)
B = (4*n+(phi-2)*pi)/(4*n+(phi-2)*pi*r)
products = [exp(-2*d*lo*r)*B**tau for d in H]
bound = upper*sum(w*w for w in W[T[1]+1])*max(products)  # zero variance term
losses = [sum(d*w*w for d,w in zip(H,W[u]))/2 for u in (t,t+1)]
assert min(losses) > bound
prefix = rates[T[1]:t]
lhs20 = prod((1-lower*e)**2 for e in prefix)
assert lhs20 > products[0]
lhs23 = exp(-2*lower*sum(prefix))
rhs23 = exp(-2*lower*sum(rate(1+cos(a)) for a in angles[:r]))
assert rhs23 < lhs20 <= lhs23
print('4n, tau, B:', 4*n, tau, B)
for name, values in [('rates',prefix), ('losses',losses), ('bound and gap',[bound,losses[0]-bound]),
                     ('p. 29 (20)',[lhs20,products[0]]), ('(23)',[lhs23,rhs23])]:
    print(name, *(f'{v:.6f}' for v in values))

for n in (64, 1024, 16384):
    a, r = F(1, n*n), isqrt(n)
    budget, T = n+2, (0, 1, n+1)
    assert T[1] < T[1]+r < T[2] == budget-1 and 0 < a < hi
    first = rate(1, a)
    x1 = 1/(1-first)
    assert (1-first)*x1 == 1 and 0 < first*upper < 1
    prefix = []
    for j in range(1, n+1):
        theta = (2*j-1)*pi/(2*n)
        A = 1+cos(theta+pi)
        eta = rate(A, a)
        assert 0 < A < 2 and a < eta < hi and 0 < eta*upper < 1
        if j <= r:
            assert A <= (pi*j/n)**2/2
            prefix.append(eta)
    total = sum(prefix)
    assert total <= r*(a+(hi-a)*(pi*r/n)**2/4)
    B = (4*n+2*pi)/(4*n+2*pi*r)
    tau = 4*lower*(hi-a)*(1+cos((2*r-1)*pi/(2*n)))*n/(2*pi)
    bound = upper*exp(-2*lower*a*r)*B**tau
    for m in (r-1, r):
        x = prod(1-e for e in prefix[:m])
        assert 1-total <= x <= 1 and x*x/2 > bound
        print('n, updates, loss, bound:', n, m, x*x/2, bound)
    print('sum, tau/n, scaled log B, log(B^tau)/r:', total, tau/n, -2*n*log(B)/(pi*r), tau*log(B)/r)
# Repair: with the shift kept, products of (1-eta*d)^2 over updates i+1..r stay below exp(-2*rho*d*E) in every phase.
n, a, tested = 64, 0.01, (0, 1, 2, 4, 30)
for k in (1, 2):
    sign = (-1)**(k-1)
    A = [1+sign*cos((2*q-1)*pi/(2*n)) for q in range(1, n+1)]
    s = [q+sign*sin(pi*q/n)/(2*sin(pi/(2*n))) for q in range(n+1)]
    assert all(abs(sum(A[:q])-s[q]) < 1e-9 for q in range(n+1))
    for p in tested:
        for b in (0.5, 0.9):  # eta_max*lambda_u = 1 and 1.8
            m, rho = max(p, 2), min(1, 2/(b*upper)-1)
            eta = [a+(b-a)*2*v/(2*p+(2-p)*v) for v in A]
            for d in H:
                for i in range(n):
                    x = 1
                    for r in range(i+1, n+1):
                        x *= (1-eta[r-1]*d)**2
                        E = (r-i)*a+(b-a)*(s[r]-s[i])/m
                        assert x <= exp(-2*rho*d*E)*(1+1e-9)
print('(39), (40): bounds with the shift kept hold for odd and even k and phi in', tested)
print('OK')
