from sympy import Matrix, Rational, diff, exp, eye, log, simplify, symbols, zeros

print('Theorem 2.4 Part 1, p. 4; task rank p. 3; Appendix B (6), p. 17')
X = Matrix([[1, 1], [1, 2]])
labels = [1, 2]
n = X.cols
I = eye(2)
Y = Matrix.hstack(*(I[:, y-1] for y in labels))
P = Y * (Y.T * Y).inv() * Y.T
assert Y == P == I
W1 = I
W2 = Matrix([[5, 1], [-1, 5]]) / 2
r = symbols('r', integer=True, positive=True)
x = Matrix([1, r])
assert all(z.is_positive for z in W1 * x)
residual = W2 * (W1 * x) - W2 * x
assert residual.dot(residual) == 0
pre = W1 * X
assert all(v > 0 for v in pre)
H = pre.applyfunc(lambda v: max(0, v))
Z = W2 * H
assert Z == Matrix([[6, 7], [4, 9]]) / 2
print('hidden, logits:', H, Z)

eta, gamma = Rational(1, 2), 1
assert 0 < eta < 1 and gamma > 0
for W, phi, scale in [(W1, H, 1), (W2, Z, Rational(13, 2))]:
    k = (phi * P * phi.T / n).rank()
    assert phi.rank() >= k == 2 and phi.det() == scale
    sv = phi.singular_values()
    energy = simplify(sum(s*s for s in sv[:k]) / sum(s*s for s in sv))
    assert energy == 1 and energy >= eta
    # Full rank: all left singular directions span the column space.
    proj = phi * (phi.T * phi).inv() * phi.T
    assert proj == I and W.T * W == W * W.T == scale * I
    for A in (W, W.T):
        for j in range(A.cols):
            w = proj * A[:, j]
            assert w.dot(w) == scale and scale >= gamma
    print('det, task rank, energy, eta, gamma, Gram:', phi.det(), k, energy, eta, gamma, W.T * W)

# Differentiate log-sum-exp minus the correct logit.
u, v = symbols('u v', real=True)
loss = log(exp(u) + exp(v))
J, G = [], []
a, b = symbols('a b', real=True)
step = Matrix([a, b])
M = Matrix([[1, 0], [1, 0]])
updated = (W2 + M.multiply_elementwise(Matrix.hstack(step, step))) * H
margins = []
for i, y in enumerate(labels):
    g = Matrix([diff(loss, z) for z in (u, v)]) - Y[:, i]
    g = simplify(g.subs({u: Z[0, i], v: Z[1, i]}))
    j = updated[:, i].jacobian(step)
    assert g != zeros(2, 1) and j == I and j.rank() >= k > 0
    G.append(g)
    J.append(j)
    margins.append(updated[y-1, i] - updated[2-y, i])
q = 1 / (1 + exp(1))
assert G[0] == Matrix([-q, q]) and G[1] == -G[0]
terms = [j.T * g for j, g in zip(J, G)]
restricted = sum(terms, zeros(2, 1)) / n
full = Matrix.hstack(*G) * H.T / n
assert terms == G and restricted == full[:, 0] == zeros(2, 1)
assert full[:, 1] == G[1] / 2 != zeros(2, 1)
stack = Matrix.vstack(*J)
assert stack.rank() == stack.cols < stack.rows
assert stack.T * Matrix.vstack(*G) == n * restricted
print('Jacobians, terms, restricted gradient, W2 gradient:', J, terms, restricted, full)

d = a - b
assert margins == [1+d, 1-d] and sum(margins) / n == 1
t = symbols('t', real=True)
s = log(1 + exp(-t))
curvature = simplify(diff(s, t, 2))
assert curvature.is_positive
# Jensen lower bound is attained by the unchanged column.
L = sum(s.subs(t, m) for m in margins) / n
best_decrease = simplify(L.subs({a: 0, b: 0}) - s.subs(t, sum(margins)/n))
assert best_decrease == 0
print('margins, curvature, best decrease:', margins, curvature, best_decrease)
print('OK')
