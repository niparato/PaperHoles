from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, exp, isqrt, log, sqrt

print('Definition 4.1; Theorem 4.2 (28), (29), (30); Lemma 4.5 (36), (37)')
# Product law for one coordinate, the response noise and a second coordinate.
signs = (-1, 1)
rows = list(product(signs, repeat=5))
x, w, eps, x2, w2 = zip(*rows)

def mean(values):
    return F(sum(values), len(rows))

for a, b in product((x, w, eps, x2, w2), repeat=2):
    assert mean(a) == 0 and max(map(abs, a)) == 1
    assert mean(i*j for i, j in zip(a, b)) == int(a is b)
# Bounded centered signs have proxy variance 1 by Hoeffding's lemma;
# independence adds the proxies with weights u_j^2 summing to one.
sx, sw, se = (max(map(abs, a)) for a in (x, w, eps))
sz2 = sx**2 + sw**2
eigen = norm = mean(i*i for i in x)  # all diagonal entries equal
cov_w = mean(i*i for i in w)
z = [i+j for i, j in zip(x, w)]
assert mean(i*i for i in z) == sz2 == 2
law = Counter(i*j for i, j in zip(z, eps))
prob = {k: F(v, len(rows)) for k, v in law.items()}
assert prob == {-2: F(1,4), 0: F(1,2), 2: F(1,4)}
m2, m4 = (sum(p*k**r for k, p in prob.items()) for r in (2, 4))
# ES^4 = n*m4 + 6*binom(n,2)*m2^2
quad = 3*m2**2
linear = m4-quad
assert (m2, quad, linear) == (2, 12, -4)
limit = (m2-1)**2/(2*quad)
assert linear < 0 and limit == F(1,24)
print(prob, f'ES^2={m2}n, ES^4={quad}n^2{linear}n, tail > {limit}')
entry = max(map(abs, z))**2 + cov_w
signal = max(i*j for i, j in zip(z, x))
loss = entry + signal
assert (entry, signal, loss**2) == (5, 2, 49)
base = sx**2 + sw*sx + sz2 + norm
assert base == 5 and se == 1
print(f'gradient >= 1/sqrt(n)-{loss}B, positive for n>{loss**2}; coefficient {base}+sqrt({sz2})')

# Finite instance of the sequence; the text treats arbitrary fixed constants.
c0 = cp = c1 = c2 = 1
n = d = 1024
B = F(1,n)
theta = [B] + [0]*(d-1)
s = sum(t != 0 for t in theta)
assert s == 1 and sum(map(abs, theta)) == B
ratio = sz2**2/eigen**2
assert ratio == 4 and n >= cp*s*max(ratio,1)*log(d)
lam = c0*B*(base+sqrt(sz2)*se)*sqrt(log(d)/n)
bound = lam*sqrt(s)/eigen
lemma_fail = c1*d**(-c2)
fail = c1*exp(-c2*n*min(1/ratio,1)) + lemma_fail
assert isqrt(n)**2 == n
fourth = n*m4 + 6*comb(n,2)*m2**2
pz = (n*m2-n)**2/(2*fourth)
assert pz > limit > fail >= lemma_fail
# Worst feasible first component of Gamma*v minus the upper bound on gamma_1.
grad = -entry*B - (signal*B - F(isqrt(n),n))
assert grad > lam/2 > 0 and -grad-lam < 0
error_floor = theta[0]  # distance to v_1 <= 0
assert error_floor > bound and B < 1
print('n=d=', n, 'tail >=', pz, 'failure bounds', fail, lemma_fail)
print('error >=', error_floor, '>', bound, '; dual norm >=', grad, '>', lam/2)
# Repair: lambda_n = c0*(sigma_z*sigma_eps + B*base)*sqrt(log(d)/n). With s*tau_n^2 <= lambda_min/128 (p. 7)
# and |D|_1 <= 2*sqrt(s)*|D|_2, the chain (20) reads
# (1/2 - 4/128)*lambda_min*|D|_2^2 <= (3/2)*lambda_n*sqrt(s)*|D|_2.
factor = F(3,2)/(F(1,2) - F(4,128))
repaired = 4*c0*(sqrt(sz2)*se + B*base)*sqrt(log(d)/n)*sqrt(s)/eigen
assert factor <= 4 and 2*B < repaired  # both points lie in the l1 ball of radius B
print('repair, (20), (33), Lemma 4.3: error <=', factor, '* lambda_n*sqrt(s)/lambda_min; here 2B =', 2*B, '<', repaired)
print('OK')
