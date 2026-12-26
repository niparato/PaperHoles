from fractions import Fraction as F
from math import comb, prod

print('Theorem 4.1, Definition 2.2, pp. 19-20')
d, K, r, delta = 7, 6, 6, 1
p = F(1, 10**7)
w = (p, p, 1-2*p)
c = 3*p/w[2]
a, b = (1000, 500, 1), (2, 1, -c)
components = {(sign*u, v)+(0,)*(d-2): mass/2
              for u, v, mass in zip(a, b, w) for sign in (-1, 1)}
assert len(components) == K <= r < d
assert min(components.values()) > 0 and sum(components.values()) == 1
assert all(sum(m*z for m, z in zip(components.values(), col)) == 0
           for col in zip(*components))
# Definition 2.2: probabilities of the two component indices.
for i, wi in components.items():
    for j, wj in components.items():
        assert wi*(delta*(i == j)+(1-delta)*wj) == (wi if i == j else 0)
for j in range(d):
    if j != 1:
        for u, mass in components.items():
            assert components[u[:j]+(-u[j],)+u[j+1:]] == mass
# Identity noise: E[XX^T] = I + E[UU^T]. The latter summand is diagonal.
for j in range(d):
    for k in range(j):
        assert sum(m*u[j]*u[k] for u, m in components.items()) == 0
mom = [sum(m*u[j]**2 for u, m in components.items()) for j in range(d)]
assert min(1+x for x in mom) >= 1
fisher = {j for j, x in enumerate(mom) if x > 0}
assert fisher == {0, 1}
M, N = mom[:2]
assert M == F('1.1249998') and N == 5*p+9*p*p/w[2]
print('p=10^-7, a=', a, 'M=', float(M), 'EU2^2=', N)

# e < 11/4 by bounding the series from 1/3! by a geometric sum.
e_upper = F(5, 2)+F(1, 6)/(1-F(1, 4))
assert (e_upper**2+F(1, 4))/2 < 4  # e > 2
assert F(4-1, 4+1) > F(1, 2)  # tanh(1)
t0, cutoff = F(1, 5000), 10
assert max(a)*t0*cutoff <= 2 and F(a[0], a[1]) == 2
assert 4*sum(w[:2])/w[2] < 10*p
m_small = a[2]**2*cutoff*t0 + max(a)*10*p
moment8 = sum(comb(8, j)*a[2]**(8-j)*prod(range(1, j, 2)) for j in range(0, 9, 2))
rare = [u+1 for u in a[:2]]
positive = (1+M)*t0+cutoff*m_small+max(a)*(F(moment8, cutoff**7)+p*sum(rare))
assert positive < F('0.26') < M
print('t0=', t0, 'cutoff=', cutoff, 'p coefficient=', max(a)*10,
      'moment=', moment8, 'rare=', rare, 'positive <=', float(positive), '< 0.26')

threshold = 1
assert a[2] >= threshold
factor = F(threshold*a[1], 2)
hC = F('0.02')
assert max(b)*2*(10*p+M/(factor*w[2])) < hC
print('xm/q >=', factor, 'in large argument region; E_C h <', float(hC))
cut = 400
prob = min(1-F(1, (u-cut)**2) for u in a[:2] if u > cut)
assert min(a[:2]) > cut and prob == F('0.9999')
gaps = [int((a[0]-u)*t0*cut) for u in a[1:]]
ratio = sum(2*mass/w[0]*F(1, 2**gap) for mass, gap in zip(w[1:], gaps))
epsilon, lower = F('0.001'), F('1.99')
assert ratio < epsilon and 2*prob/(1+epsilon)-c > lower
print('cut=', cut, 'prob >=', float(prob), 'gaps=', gaps, 'ratio <', float(epsilon), 'h means >', float(lower))
# Compare the two sides on p. 20 using certified bounds.
coeff = [mass*v/p for mass, v in zip(w, b)]
assert coeff == [2, 1, -3]
left = sum(z*(lower if z > 0 else hC) for z in coeff)
right = F('5.001')
assert N/p < right < left
print('E[U2 h]/p >', float(left), 'EU2^2/p <', float(right), 'L_s/p >', float(left-right))
learned = {0} if positive < M and left*p > N else None
assert learned < fisher and len(learned) <= r
print('OK')
