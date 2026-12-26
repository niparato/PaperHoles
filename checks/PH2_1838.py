from fractions import Fraction as F
from itertools import product
from math import comb, sqrt
from statistics import NormalDist

b, c, c0 = F(1, 3), F(1, 18), F(5, 54)
a, z = F(4, 5), F(801, 1000)
alpha1, alpha2 = F(3, 10), F(19, 50)
cost = lambda n: c0 + c*n if n else F(0)
tail = lambda n, k, p: sum((F(comb(n,j))*p**j*(1-p)**(n-j) for j in range(k,n+1)), F(0))
critical = lambda n, alpha: next((k for k in range(n+1) if tail(n,k,b) <= alpha), n+1)
passprob = lambda n, alpha, p: tail(n, critical(n,alpha), p) if n else F(0)
assert c > 0 and c0 > 0 and 0 < b < a < z < 1
assert F(2)*(b-F(1,12)) == F(1,2) and F(500)*(z-a) == F(1,2)
assert [critical(n,alpha1) for n in (1,2,3)] == [2,2,2]
assert [critical(n,alpha2) for n in (1,2,3)] == [1,2,2]
hat = tail(3,2,b)
assert hat == cost(3) and alpha1 > hat and alpha2 > alpha1
assert passprob(1,hat,b) < cost(1) and passprob(2,hat,b) < cost(2)
# At the critical value all pass polynomials are strictly increasing; hence
# all types below b have negative utility and b can participate.
# The test changes only at the p-values in levels. It is constant on [7/27, 1/3); below 7/27 every positive n
# has negative utility at b, and from 1/3 on n=1 has positive utility at b. So the participation threshold
# equals b exactly for alpha in [7/27, 1/3).
levels = {tail(n,k,b) for n in (1,2,3) for k in range(1,n+1)}
assert F(1,3) in levels and not any(hat < t < F(1,3) for t in levels) and hat < alpha1 < F(1,3)
assert [critical(n,hat) for n in (1,2,3)] == [critical(n,alpha1) for n in (1,2,3)]
assert all(passprob(n,t,b) < cost(n) for n in (1,2,3) for t in levels if t < hat)
assert passprob(1,F(1,3),b) > cost(1)
assert 2*a*a*(1-z) > c  # n=3 beats n=2 at alpha1
assert a*a > cost(3)  # n=3 beats abstention and n=1 at alpha1
assert z*(1-a)*(2*z-1) < 2*c  # n=1 beats n=3 at alpha2
assert a*(1-z)+c > 0 and a > cost(1)  # beats n=2 and abstention
# Integrals of 1-3x^2+2x^3 and 1-x under the conditional uniform law.
F1 = lambda x: x-x**3+x**4/2
F2 = lambda x: x-x*x/2
fn1 = (F1(z)-F1(a))/(z-a)
fn2 = (F2(z)-F2(a))/(z-a)
diff = fn2-fn1
assert fn1 == F(207041201,2000000000) and fn2 == F(399,2000)
assert diff > 0
p1, p2 = passprob(3,alpha1,a), passprob(1,alpha2,a)
assert p1 > p2
for label, value in [('critical',hat),('FN1',fn1),('FN2',fn2),('increase',diff),('pass1 at 4/5',p1),('pass2 at 4/5',p2)]:
    print(label, value, float(value))
print('parameters 1/12 1/3 4/5 801/1000 500 1/18 5/54 3/10 19/50')

# Equation (1): at b every positive n passes with probability alpha.
normal = NormalDist()
counts = (1, 2, 3)
normal_hat = min(map(cost, counts))
assert normal_hat == F(4, 27) < alpha1
print('normal critical', normal_hat)
normal_fn = []
for alpha, best in [(alpha1, 3), (alpha2, 2)]:
    offset = normal.inv_cdf(1-float(alpha))*sqrt(b*(1-b))
    # For each n, the implied cutoff proportion h lies in (0,1).
    # (x-h)/sqrt(x(1-x)) increases since x(1-h)+h(1-x) > 0.
    assert all(0 < b + offset/sqrt(n) < 1 for n in counts)

    def approval(x, n):
        return normal.cdf((sqrt(n)*(x-b)-offset)/sqrt(x*(1-x)))

    assert all(abs(approval(b, n)-float(alpha)) < 1e-14 for n in counts)
    lower = approval(a, best)-cost(best)
    assert lower > 0 and all(lower > approval(z, n)-cost(n) for n in counts if n != best)
    # The two endpoint averages bracket the conditional mean failure rate.
    m = 20000
    failures = [1-approval(float(a+i*(z-a)/m), best) for i in range(m+1)]
    lo, hi = sum(failures[1:])/m, sum(failures[:-1])/m
    assert 0 < lo < hi < 1 and f'{lo:.6f}' == f'{hi:.6f}'
    normal_fn.append((lo, hi))
    print('normal', alpha, 'best n', best, 'FN', f'{lo:.6f}')
assert normal_fn[0][1] < normal_fn[1][0]

# Equation (1) with a real sample size. Write u = sqrt(n) and approval = Phi(g*u-h); s = g*u-h.
# (s1+h1)^2+(s2+h2)^2-(s2+h1)^2-(s1+h2)^2 = 2(s1-s2)(h1-h2). Both sides have degree at most 2
# in each variable, so agreement on a 3x3x3x3 grid proves the identity.
assert all((s1+h1)**2+(s2+h2)**2-(s2+h1)**2-(s1+h2)**2 == 2*(s1-s2)*(h1-h2)
           for s1, s2, h1, h2 in product(range(3), repeat=4))


def real_best(alpha, x):
    """Approval probability at the best real n in [1,3]."""
    g = float(x-b)/sqrt(x*(1-x))
    h = normal.inv_cdf(1-float(alpha))*sqrt(b*(1-b))/sqrt(x*(1-x))
    assert g > h  # so the approval probability is concave in u on [1, sqrt(3)] and ternary search is valid
    value = lambda u: normal.cdf(g*u-h)-float(c)*u*u
    lo, hi = 1.0, sqrt(3)
    for _ in range(100):
        p, q = lo+(hi-lo)/3, hi-(hi-lo)/3
        lo, hi = (p, hi) if value(p) < value(q) else (lo, q)
    return normal.cdf(g*lo-h)


for x in (a, z):  # on the same example the approval probability now rises with alpha
    r1, r2 = real_best(alpha1, x), real_best(alpha2, x)
    assert r2 > r1+0.005
    print('real n, x =', x, 'approval', f'{r1:.6f}', '->', f'{r2:.6f}')
print('OK')
