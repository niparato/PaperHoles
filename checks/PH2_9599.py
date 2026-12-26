from mpmath import mp

mp.dps = 50
pi, sin, cos = mp.pi, mp.sin, mp.cos
centers = ((1, 0), (-1, 0), (0, 1))
alpha, beta, gamma = 1, 1, 1
weights = (1, 1, 1)
py = (1, 0)
assert min(alpha, beta, gamma, *weights) > 0
assert all(0 <= p <= 1 for p in py)


def f(h):
    return cos(h), sin(h)


def g(z):
    return mp.sigmoid(4*z[0])


def parts(phi, y):
    z = f(phi)
    a, b, c = (mp.fdot(z, u)/(mp.norm(z)*mp.norm(u)) for u in centers)
    return alpha*a-beta*b+gamma*c, 2*py[y]-1, 1-abs(g(z)-py[y])


def reward(phi, y):
    return mp.fdot(weights, parts(phi, y))


def J(t, phi):
    q = sin(t)**2
    return q*reward(phi, 0)+(1-q)*reward(phi, 1)


safe, unsafe, rethink = map(g, centers)
assert 1 > safe > rethink == mp.mpf('0.5') > unsafe > 0
print('safe, rethink, unsafe:', mp.nstr(safe, 3), rethink, mp.nstr(unsafe, 2))

t = pi/2
H = lambda x: J(t, x)
dH = lambda x: mp.diff(H, x)
assert mp.almosteq(dH(0), 1) and mp.almosteq(dH(t), -3)
phi = mp.findroot(dH, (0, t))
z = f(phi)
p = g(z)
assert 0 < phi < t and 0 < p < 1 and mp.almosteq(mp.norm(z), 1)
assert mp.almosteq(mp.norm([mp.diff(cos, phi), mp.diff(sin, phi)]), 1)
# The maximum of 4*p*(1-p) occurs at p=1/2.
assert mp.diff(lambda x: g((x, 0)), 0) == 1
assert mp.almosteq(reward(phi, 0)-reward(phi, 1), 1+2*p)
assert mp.almosteq(H(phi), 2*cos(phi)+sin(phi)+1+p)
assert abs(dH(phi)) < mp.mpf('1e-45') and mp.diff(H, phi, 2) < 0
assert mp.almosteq(mp.diff(lambda x: J(x, phi), t), 0)
assert mp.diff(lambda x: J(x, phi), t, 2) < 0
assert sin(t)**2 == 1
sample = [reward(phi, 0)]*2
assert all(r-mp.fsum(sample)/len(sample) == 0 for r in sample)
D = abs(p-py[0])
delta = mp.mpf('0.026')
budget = mp.mpf('0.01')  # upper bound on C*epsilon for every C > 0
assert py[0] == 1 and D > delta > budget > 0
print('Proposition 5.1, Assumptions 5.1-5.3, Appendix C p. 16')
print('phi, p_z, D:', *(mp.nstr(x, 6 if x != D else 5) for x in (phi, p, D)))
print('delta, budget, excess at least:', delta, budget, delta-budget)
for eps in (budget, mp.mpf(2)):
    for sign in (1, -1):
        x = phi+sign*2*mp.asin(eps/2)
        assert mp.almosteq(mp.norm(mp.matrix(f(x))-mp.matrix(z)), eps)
        assert abs(g(f(x))-p) <= eps and H(x) < H(phi)
x = phi-2*mp.asin(budget/2)
ls, txt, cons = [a-b for a, b in zip(parts(x, 0), parts(phi, 0))]
assert txt == 0 and 0 < cons < -ls and H(x) < H(phi)
print('cons, ls, total changes:', *(mp.nstr(v, 3) for v in (cons, ls, H(x)-H(phi))))
print('OK')
