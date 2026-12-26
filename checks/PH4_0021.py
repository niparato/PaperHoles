from fractions import Fraction as F
from math import comb, factorial, log

print('Theorem 3.1 p. 9; (11), (12)-(14), (16), (17), (18), (19), (108); Lemma C.1 pp. 22-23 (67); p. 27')
m = 64
P, N = m*m, m-1
assert P > N > 0
print('d=2^(4j), P,N =', P, N)
t = log(2)/2
theta = F(1, 2)  # exp(-2t)
delta = 1-theta
z = -1
assert t > 0 and 0 < delta < 1 and z < 0
law = [(F(1, 2), F(2, 3)), (F(2), F(1, 3))]
assert all(s > 0 and w > 0 for s,w in law)

def E(f):
    return sum(w*f(s) for s,w in law)

variance = E(lambda s:s)
tail = 2*max(s for s,w in law)
assert E(lambda s:1) == 1 and variance == 1 < 2 and tail == 4
assert E(lambda s:s**2) > variance**2
print('S, probability:', *[(str(s),str(w)) for s,w in law], 'tail constant', tail)

def g(s): return theta*s

def h(s): return g(s)+delta

assert E(h) == 1 and E(lambda s:h(s)**2) > 1
print('h:', *(h(s) for s,w in law))

# Wick expansion: choose k cross pairs, then pair remaining factors locally.
sigma = [-1, 0, 1, 1]

def pairs(n):
    if n % 2: return 0
    return factorial(n)//(2**(n//2)*factorial(n//2))

def local(k, v):
    return sum(a*comb(i,k)*pairs(i-k)*v**((i-k)//2)
               for i,a in enumerate(sigma) if i >= k)

hermite = [local(k,1) for k in range(4)]
assert hermite == [0,3,1,1]
K = [factorial(k)*a*a for k,a in enumerate(hermite)]
a = hermite[1]
b2 = delta*a*a
v2 = sum(c*theta**k for k,c in enumerate(K))-a*a*theta
s2 = sum(K)-a*a*theta-v2-b2
assert (a,b2,v2,s2) == (3,F(9,2),F(5,4),F(27,4))
print('Hermite',hermite,'kernel',K,'a,b^2,v^2,s^2',a,b2,v2,s2)

# For k>=1 the local factors are monomials in the marginal variance.
coeff = []
for k in range(1,4):
    power = int(k == 1)
    assert all(local(k,x) == hermite[k]*x**power for x in (0,1,2))
    coeff.append(K[k]*E(lambda s:h(s)**(2*power)*(h(s)**k-g(s)**k)))
assert coeff == [F(81,16),F(3,2),F(51,8)]
shift = sum(coeff[1:])
print('covariance',*coeff,'shift',shift)

def diagonal(v):
    return sum(factorial(k)*local(k,v)**2*v**k for k in range(4))

actual = E(lambda s:diagonal(h(s)))
predicted = diagonal(1)
assert actual == F(751,32) and predicted == 17 and actual != predicted
print('(67)',actual,'vs',predicted)
upper = 1/(shift-z)
lower = (P-1-N)/(P*(s2-z))
assert lower > upper and lower-upper == F(505,35216)
print('upper, lower, gap',upper,lower,lower-upper)

# Repair: for the replaced matrix, (17), (18) and the normalized trace of R(U-zI)=I give (19), for any Sigma.
def sides(q, dl, atoms):
    shat, rhat = b2*P+1/q, P*a*a*theta/(1+dl)
    s = sum(w/(shat+x*rhat) for x,w in atoms)
    r = sum(w*x/(shat+x*rhat) for x,w in atoms)
    c = v2/(1+dl)+s2-z
    trace = c*q+b2*s+a*a*theta*r/(1+dl)
    return P*c+(1-P)/q-s/q**2, P/q*(trace-1)

for q in (F(1,9), F(2,7), F(5,3)):
    for dl in (F(1,4), F(3), F(11,2)):
        for atoms in ([(F(1),F(1))], [(F(1,2),F(1,2)), (F(3,2),F(1,2))], [(F(0),F(1,3)), (F(4),F(2,3))]):
            left, right = sides(q, dl, atoms)
            assert left == right
print('(17), (18) and the trace identity give (19)')
print('OK')
