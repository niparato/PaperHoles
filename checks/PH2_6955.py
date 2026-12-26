from sympy import Matrix, Rational, exp, eye, log, sqrt, symbols, zeros

print('Theorem 3.1 (p. 6), (9), (10); Appendix C.1 pp. 21, 24, (23)-(25)')
x, y = symbols('x y', real=True)
sigma = symbols('sigma', positive=True)
a = Matrix([x, y])
e1, e2 = eye(2).columnspace()
u = Matrix([3, 4]) / 5
H = [e1, -e1, u, -u]
N = len(H)
assert sum(H, zeros(2, 1)) == zeros(2, 1)
assert all(h.dot(h) == 1 for h in H + [e1])
s = [a.dot(h) for h in H]
initial = {x: 1, y: 0}
scores = [t.subs(initial) for t in s]
assert len(set(scores)) == N
C = sum((h*h.T for h in H), zeros(2)) / N
print('scores:', scores, 'C:', C, '= 1/25 times', 25*C)
assert 25*C == Matrix([[17, 6], [6, 8]])

A = zeros(2, 4)
W = zeros(2)
loss = 0
term23 = zeros(2, 1)
for i, (h, label) in enumerate(zip(H, [0, 1, 0, 1], strict=True)):
    K = [exp(-(s[i]-t)**2/sigma**2) for t in s]
    assert K[i] == 1 and all(k.is_positive for k in K)
    beta = [k/sum(K) for k in K]
    z = sum((b*v for b, v in zip(beta, H)), zeros(2, 1))
    Z = Matrix(symbols('z0:2'))
    logits = A*h.col_join(Z)
    ce = log(sum(exp(t) for t in logits)) - logits[label]
    g = Matrix([ce.diff(t)/N for t in Z])
    assert g == W*Z == W*z
    loss += ce.subs(dict(zip(Z, z)))/N
    for b, t in zip(beta, s):
        term23 -= 2*b*(s[i]-t)*h*h.dot(W*h)/(N*sigma**2)
grad = Matrix([loss.diff(t) for t in a])
term24 = -2*C*e1/sigma**2
residual = e2.dot(grad-term24)
assert loss == log(2) and grad == term23 == zeros(2, 1)
assert residual*sigma**2 == Rational(12, 25) > 0
print('loss:', loss, 'gradient and (23) leading term:', grad)
print('(24) leading term:', term24, 'tangent remainder:', residual)

lo, hi = sorted(C.eigenvals())
eta = 1
assert 0 < lo < hi and 0 < eta < 2/hi
p, q = Matrix([2, 1])/sqrt(5), Matrix([1, -2])/sqrt(5)
assert C*p == hi*p and C*q == lo*q
assert p.dot(q) == 0 and p.dot(p) == q.dot(q) == 1
assert e1.dot(p) > 0 and e1.dot(q) > 0
print('eigenvalues:', hi, lo, 'step upper bound:', 2/hi)
for sign in (-1, 1):
    M = eye(2) + sign*eta*C
    f, g = p.dot(M*p), q.dot(M*q)
    print('sign:', sign, 'multipliers:', f, g, 'ratio:', f/g)
    assert (M*e1).dot(p)/(M*e1).dot(q) == f/g * e1.dot(p)/e1.dot(q)
    if sign == -1:
        assert 0 < f/g == Rational(1, 4) < 1 and g > 0
        assert e2.dot(M*e1) != 0
    else:
        assert f > g > 0
print('OK')
