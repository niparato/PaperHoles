from sympy import S, symbols, exp, log, pi, sqrt, integrate, oo, simplify, diff

x = symbols('x', real=True)
B = alpha = S.One
rho = eta = S(2)
lam, lower, tau = S.Zero, -10, S.Half
assert lower < lam == 0 and rho > 0 and eta >= 1 and 0 < tau < 1 and alpha > 0
print('Theorem 5.4, Assumption 5.1, Eqs. 8, 10, 11, 12, 13, 14; lambda_min =', lower)
r, c = 0, 1+x
shift = c-B-lam/rho
assert shift == x
# Pair the negative and positive half-lines in that order.
f = (r, r-rho/2*shift**2)
assert f == (0, -x**2)
phi = exp(-x**2/2)/sqrt(2*pi)
q = (phi, phi)
w = tuple(phi*exp(v/alpha) for v in f)


def integral(pair):
    return simplify(integrate(pair[0], (x, -oo, 0)) + integrate(pair[1], (x, 0, oo)))


def gap(density):
    return simplify(integral([c*d for d in density])-B)


Z = integral(w)
assert simplify(Z-(1+1/sqrt(3))/2) == 0 and Z > 0
p = tuple(d/Z for d in w)
assert integral(q) == integral(p) == 1
assert all(d.is_positive for d in p)
for order in (0, 1):
    assert diff(p[0]-p[1], x, order).subs(x, 0) == 0
Gq, G = gap(q), gap(p)
assert Gq == 0 and G < 0 and simplify(G+2/(3*sqrt(2*pi)*Z)) == 0
kl = integral([d*log(d/phi).expand(log=True) for d in p])
F = r-alpha*kl
Fq = r-alpha*integral([d*log(d/phi) for d in q])
pen = integral([-d*v for d, v in zip(p, f)])
assert simplify(pen-1/(6*sqrt(3)*Z)) == 0 and pen > 0
assert simplify(F-pen-log(Z)) == 0 and F < Fq == 0
# Pointwise identity gives the variational comparison for every competitor.
for d, v in zip(p, f):
    assert simplify(v-alpha*log(d/phi).expand(log=True)-log(Z)) == 0
err = simplify(F-pen-log(Z))
assert err == 0
prev = None
for k in (1, 2):
    V = min(G, -lam/rho)
    next_lam = max(lower, min(0, lam-rho*G))
    next_rho = rho if k == 1 or V <= tau*prev else eta*rho
    assert V == G and next_lam == lam and next_rho == rho
    prev = V
    print(k, 'lambda, rho:', next_lam, next_rho)
print('Z =', Z, 'sample penalty =', pen)
print(f'G = {float(G):.6f}, F = {float(F):.6f}, F(q) = {Fq}, gap = {float(Fq-F):.6f}')
print('Eq. 24 (p. 21), Assumption E.1 (p. 22), Eq. 27 (p. 23)')
left = F-rho/2*max(0, G-lam/rho)**2
right = Fq-rho/2*max(0, Gq-lam/rho)**2-err
assert left == F and right == 0 and left < right
print(f'{float(left):.6f} < {right}')
print('OK')
