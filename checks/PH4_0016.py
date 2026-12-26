from sympy import Matrix, Rational as Q, cancel, expand, simplify, solve, sqrt, symbols


communities = ({1, 2}, {3, 4})
m = len(communities[0])
n = sum(map(len, communities))
assert all(len(group) == m for group in communities)
assert set.union(*communities) == set(range(1, n + 1))


def B(x, y):
    return Matrix(n, n, lambda i, j: x if any(
        {i + 1, j + 1} <= group for group in communities) else y)


X = Matrix([[1, 2, 2, 0, 0]] * m + [[1, 0, 0, 2, 2]] * m)
K0 = X * X.T / X.cols
assert K0 == B(Q(9, 5), Q(1, 5)) and min(K0) > 0
assert K0.eigenvals() == {4: 1, Q(16, 5): 1, 0: 2}
S0, D0 = K0[0, 0] + K0[0, m], K0[0, 0] - K0[0, m]
r0 = D0 / S0
assert S0 > D0 > 0 and r0 == Q(4, 5)
print('X, K0, spectrum:', X, K0, K0.eigenvals())
print('S0, Delta0, r0:', S0, D0, r0)

P, Qb, S, D, r = symbols('P Q S D r')
p, q = (3 + sqrt(3)) / 12, (3 - sqrt(3)) / 12
values = {P: p, Qb: q}
assert 0 < q < p < 1 and simplify(p / q) == 2 + sqrt(3)
A = B(P, Qb)
assert A == A.T and all(0 < entry < 1 for entry in A.subs(values))
beta = m**2 * (P + Qb)**2
F = 2 * (P**2 - P*Qb + Qb**2) / (P + Qb)**2
c = (P**2 + Qb**2) / (P + Qb)**2
b, f, coeff = [simplify(t.subs(values)) for t in (beta, F, c)]
assert b == f == 1 and coeff == Q(2, 3)
print('p, q, p/q:', p, q, simplify(p/q))
print('beta, F, c:', b, f, coeff)

# Linear attention and activations, all three variance factors one.
K = B((S + D)/2, (S - D)/2)
next_K = K.multiply_elementwise(A*K*A) + A*K.multiply_elementwise(K)*A
x1, y1 = next_K[0, 0], next_K[0, m]
assert (next_K - B(x1, y1)).applyfunc(expand).is_zero_matrix
new_S, new_D = expand(x1 + y1), expand(x1 - y1)
assert cancel(new_S - beta*(S**2 + c*D**2)) == 0
assert cancel(new_D - beta*F*S*D) == 0
ratio = cancel((new_D/new_S).subs(D, r*S))
assert cancel(ratio - F*r/(1 + c*r**2)) == 0
update = simplify(ratio.subs(values))
assert solve(update - r, r) == [0]
assert 0 < update.subs(r, r0) < r0
print('Eq. (53), p. 32:', simplify(new_S.subs(values)), simplify(new_D.subs(values)), update)

actual = simplify(new_S.subs(values).subs({S: S0, D: D0}))
k = 1/b
predicted = k*(S0/k)**2
assert actual - predicted == coeff*D0**2 == Q(128, 75)
assert actual == Q(428, 75) and predicted == 4
print('Corollary 37: (70)-(71), p. 34 vs (60), p. 33:', predicted, actual, actual - predicted)

ell = symbols('ell', integer=True, positive=True)
claim = simplify((1-r0*f**ell)/(1+r0*f**ell))
limit = ((1-r)/(1+r)).subs(r, solve(update - r, r)[0])
assert claim == Q(1, 9) and limit - claim == Q(8, 9)
assert B(1, limit) == Matrix.ones(n) and B(1, limit).rank() == 1
assert B(1, claim).rank() == 2
print('Corollary 2, p. 8; threshold p. 35: claimed, actual, gap:', claim, limit, limit-claim)
print('Ranks:', B(1, claim).rank(), B(1, limit).rank())

# Condition F > 1 and the corrected limit, as identities in p, q > 0.
rho2 = 1 - 4*P*Qb/(P**2 + Qb**2)
step = F*r/(1 + c*r**2)
assert cancel((F - 1)/c - rho2) == 0  # square of the positive fixed point
assert cancel(1 - c - 2*P*Qb/(P + Qb)**2) == 0  # c <= 1
# F/(2 sqrt(c)) <= 1, and F r/(1 + c r^2) <= F/(2 sqrt(c)) for every r > 0:
assert cancel(1 - F**2/(4*c) - P*Qb*(4*(P - Qb)**2 + 7*P*Qb)
              / ((P + Qb)**2 * (P**2 + Qb**2))) == 0
# The map is increasing on (0, 1], since c r^2 <= 1 there:
assert cancel(step.diff(r) - F*(1 - c*r**2)/(1 + c*r**2)**2) == 0
# r'/r - 1 has the sign of rho^2 - r^2:
assert cancel(step/r - 1 - c*(rho2 - r**2)/(1 + c*r**2)) == 0
t = symbols('t')  # t = p/q; F > 1 means t^2 - 4t + 1 > 0
assert cancel((F - 1).subs(P, t*Qb) - (t**2 - 4*t + 1)/(t + 1)**2) == 0
assert solve(t**2 - 4*t + 1, t) == [2 - sqrt(3), 2 + sqrt(3)]
print('Ratio map and squared fixed point:', step, rho2)

# One pair with F > 1.
p, q = Q(7, 16), Q(1, 16)
assert 0 < q < p < 1 and p/q > 2 + sqrt(3)
values = {P: p, Qb: q}
b, f, coeff = [t.subs(values) for t in (beta, F, c)]
assert b == 1 and f == Q(43, 32) > 1 and coeff == Q(25, 32)
print('p, q, beta, F, c:', p, q, b, f, coeff)
actual_pair = tuple(t.subs(values).subs({S: S0, D: D0}) for t in (x1, y1))
paper_pair = tuple(b*S0**2*(1 + sign*r0*f)/2 for sign in (1, -1))
assert actual_pair == (Q(103, 20), Q(17, 20))
assert paper_pair == (Q(83, 20), -Q(3, 20))
assert all(a - u == 1 for a, u in zip(actual_pair, paper_pair))
print('Layer one, actual vs Corollary 37:', actual_pair, paper_pair)
update = cancel(ratio.subs(values))
fixed = max(solve(update - r, r))
assert fixed == sqrt(11)/5 < r0 and coeff*r0**2 < 1
assert cancel(update.diff(r) - f*(1-coeff*r**2)/(1+coeff*r**2)**2) == 0
assert fixed < update.subs(r, r0) < r0
assert fixed**2 == rho2.subs(values)
for start in (0.01, 0.8, 3.0):
    value = start
    for _ in range(500):
        value = float(f)*value/(1 + float(coeff)*value**2)
    assert abs(value - float(fixed)) < 1e-12
gamma = (1-fixed)/(1+fixed)
paper_gamma = ((1-r0*f**ell)/(1+r0*f**ell)).limit(ell, '+oo')
assert gamma > 0 and paper_gamma == -1 and B(1, gamma).rank() == 2
print('Update, positive fixed point, actual and claimed limits:', update, fixed, gamma, paper_gamma)
print('OK')
