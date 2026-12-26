from fractions import Fraction as F
from itertools import product
from math import isqrt


# The two inputs encode (weight, target); the label is constant.
space = set(product(((1, 1), (2, -1)), (0,)))
rho = {z: F(1, 2) for z in space}
nu = rho.copy()
for law in (rho, nu):
    assert sum(law.values()) == 1 and all(law[z] > 0 for z in space)
tv = sum(abs(rho[z] - nu[z]) for z in space) / 2
assert tv == 0
lo, hi = -10, 10
L, alpha, beta, gamma = 22, 1, 2, 1


def loss(z, w):
    (x, y), _ = z
    return F(x, 2) * (w - y)**2


# Recover the linear and second derivative coefficients of each quadratic.
b = {z: (loss(z, 1) - loss(z, -1)) / 2 for z in space}
a = {z: loss(z, 1) + loss(z, -1) - 2 * loss(z, 0) for z in space}
for z in space:
    assert alpha <= a[z] <= beta
    assert max(abs(a[z]*w + b[z]) for w in (lo, hi)) <= L
    # Centered second differences are exact for quadratics.
    for w in (lo + 1, hi - 1):
        curvature = loss(z, w+1) - 2*loss(z, w) + loss(z, w-1)
        assert curvature == a[z] and abs(curvature-a[z]) <= gamma*abs(w)


def total(sample, coeff):
    return sum(sample[z]*coeff[z] for z in space)


def fit(sample):
    w = -total(sample, b) / total(sample, a)
    assert lo < w < hi and total(sample, a)*w + total(sample, b) == 0
    return w


n = 10**6
k = isqrt(n) // 2
assert 4*k*k == n and n % 2 == 0
z1, z2 = sorted(space)
D = {z1: n//2+k, z2: n//2-k}
S = {z1: n//2-k, z2: n//2+k}
U = {z1: 0, z2: 1}
R = {z: D[z]-U[z] for z in space}
n1, n2, m = (sum(s.values()) for s in (D, S, U))
assert n1 == n2 == n and n > m*beta/alpha
assert all(min(D[z], S[z], U[z], R[z]) >= 0 for z in space)
w, retrained = fit(D), fit(R)
assert fit(rho) == F(-1, 3) != w
h = total(D, a)
g = (total(U, a)*w + total(U, b))/m
assert h == 3*n//2-k and w == (-n//2+3*k)/h and g == 2*(w+1)
assert total(S, a) == h+2*k
Hhat = (total(S, a)-total(U, a))/(n-m)
assert Hhat > 0 and total(R, a) > 0
updated = w + F(m, n-m)*g/Hhat
assert lo < updated < hi
assert retrained == w + g/(h-2) and updated == w + g/(h+2*k-2)
d = abs(retrained-updated)
assert d == F(4*k*(n+2*k), h*(h-2)*(h+2*k-2))
rhs = (n1-n2)*beta + 2*n2*beta*tv
delta = F(2*gamma*L*m*m, alpha**3*n1**2) + abs(g)*m*rhs/((n1*alpha-m*beta)*(n2*alpha-m*beta))
assert delta == F(44, n*n) and d > delta
emp = abs(total(D, a)-total(S, a))
pop = n*abs(total(rho, a)-total(nu, a))
assert emp == 2*k > pop == rhs == 0
assert d == abs(g)*emp/(total(R, a)*(n-m)*Hhat)


# The same construction for other n, with L as in (5) or L^2 as in (50).
def ratio(n, power):
    k = isqrt(n) // 2
    assert 4*k*k == n
    h = 3*n//2 - k
    bound = F(2*gamma*L**power*m*m, alpha**3*n**2)
    return F(4*k*(n+2*k), h*(h-2)*(h+2*k-2)) / bound


assert ratio(n, 1) == d/delta
large = ratio(10**8, 2)
assert ratio(n, 2) < 1 < large
# The repaired bound on this example: dimension 1 and eta = 1/12, so that sqrt(3/eta) = 6.
eta, root, sn = F(1, 12), 6, isqrt(n)
assert root**2 == 3/eta and sn**2 == n
s = F(root, 2*beta)*(F(2*gamma*L, alpha*sn) + 2*F(beta-alpha, 2*sn))
repaired = F(2*gamma*L**2*m*m, alpha**3*n1**2) + abs(g)*m*(
    abs(n1-n2)*beta + 2*n2*beta*(tv+s))/((n1*alpha-m*beta)*(n2*alpha-m*beta))
assert d <= repaired
print('Theorem 4.2, Assumption 4.1:', lo, hi, L, alpha, beta, gamma)
print('n = 10^6 =', n, 'k =', k, 'm =', m, 'TV =', tv)
print('h, w*, g, retrained, updated:', h, w, g, retrained, updated)
print('d =', d, 'Delta =', delta, 'n^2 Delta =', n*n*delta, 'ratio =', f'{float(d/delta):.2f}')
print('p. 14 (26):', emp, pop, 'lemma RHS:', rhs)
print('L^2 as in (50): n = 10^8 =', 10**8, 'ratio =', f'{float(large):.2f}')
print('repair with eta = 1/12: s =', s, 'bound =', f'{float(repaired):.3e}', '>= d')
print('OK')
