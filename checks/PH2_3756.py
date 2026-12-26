from fractions import Fraction as F

states = range(2)
p = (F(1, 2), F(1, 2))
P = (p, p)
gamma = F(9, 10)
r = (F(13, 16), F(3, 16))
theta = (2, F(7, 16))
scale = (1, 4)
eta = F(1, 32)
delta, mu, order_weight = 0, 1, 1
assert 0 < gamma < 1 and all(0 <= x <= 1 for x in r)
assert all(min(row) > 0 and sum(row) == 1 for row in P)
assert sum(p) == 1 and min(p) > 0
assert all(sum(p[i]*P[i][j] for i in states) == p[j] for j in states)
assert P[0] == P[1] and min(scale) > 0


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def residual(v):
    return tuple(r[i] + gamma*dot(P[i], v) - v[i] for i in states)


def J(v):
    return dot(p, [x*x for x in residual(v)])


V = tuple(a*t for a, t in zip(scale, theta))
truth = tuple(x + gamma*dot(p, r)/(1-gamma) for x in r)
assert residual(truth) == (0, 0)
d = residual(V)
assert truth[0]-truth[1] == r[0]-r[1] == F(5, 8)
assert V[0]-V[1] == F(1, 4) > delta >= 0 and d[0] > d[1]
assert mu > 0 and order_weight > 0
# One edge, u -> v. Both partial gradients of (15) vanish at initialization.
hat = V
displacement = tuple(h-v for h, v in zip(hat, V))
zeta = max(0, delta + hat[1]-hat[0])
At_zeta = (-zeta, zeta)
fidelity_grad = tuple(2*p[i]*displacement[i] for i in states)
inner_grad = tuple(fidelity_grad[i]+2*mu*At_zeta[i] for i in states)
assert inner_grad == fidelity_grad == (0, 0)
viol, drift = zeta**2, dot(displacement, displacement)
assert viol == drift == 0
A = tuple(tuple(int(i == j)-gamma*P[i][j] for j in states) for i in states)
gradJ = tuple(-2*sum(p[i]*d[i]*A[i][j] for i in states) for j in states)
# (107), kappa=1 and M=0; both coefficients on the right vanish.
assert -dot(gradJ, At_zeta) == -zeta**2 == dot(At_zeta, At_zeta) == 0

# Differentiate the squared loss with targets held fixed, averaging transitions.
grad = tuple(2*p[i]*scale[i]*sum(P[i][j]*(V[i]-r[i]-gamma*V[j])
                                for j in states) for i in states)
assert grad == (-d[0], -4*d[1])
h = tuple(-scale[i]*grad[i] for i in states)
b = tuple(-dot(row, h) for row in A)
linear = 2*sum(p[i]*d[i]*b[i] for i in states)
quadratic = sum(p[i]*b[i]**2 for i in states)
assert h == (F(1, 2), 2) and b == (F(5, 8), -F(7, 8))
assert linear == dot(gradJ, h) == F(13, 64) > 0 and quadratic == F(37, 64) > 0
S = tuple(a*a for a in scale)
B = tuple(tuple(int(i == j)-eta*S[i]*A[i][j] for j in states) for i in states)
assert min(map(min, B)) >= 0 and max(map(sum, B)) == 1-eta/10 < 1
plus = tuple(scale[i]*(theta[i]-eta*grad[i]) for i in states)
assert residual(plus) == tuple(d[i]+eta*b[i] for i in states)
assert J(plus)-J(hat) == linear*eta+quadratic*eta**2 > 0
assert J(plus) > J(V) == J(hat)

print('Theorem 3.6 p. 6; (7), (15), (18), (20); G.6 pp. 33, 34 (106), (107)')
for name, values in [('p', p), ('r', r), ('theta', theta), ('V', V), ('d', d),
                     ('S diagonal', S), ('h', h), ('b', b)]:
    print(name, *values)
print('gamma', gamma, 'eta', eta, 'gaps', truth[0]-truth[1], V[0]-V[1])
print('linear', linear, 'quadratic', quadratic, 'viol', viol, 'drift', drift)
print('J(V+)', J(plus), 'J(V)', J(V), 'J(hat)', J(hat))
print('OK')
