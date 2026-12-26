from sympy import Matrix, Rational, cancel, diff, exp, log, simplify, symbols


def sigmoid(u):
    return 1 / (1 + exp(-u))


x = 1
W = (-log(3), log(3))
B = C = (1, 1)
A = (1 / sigmoid(1), 4 / sigmoid(1))
assert len(W) == len(A) == len(B) == len(C) == 2
assert all(a.is_real for a in map(simplify, W + A + B + C))
experts = [simplify(a * b*x * sigmoid(b*x) * c*x) for a, b, c in zip(A, B, C)]
assert experts == [1, 4]
u, y, t = symbols('u y t', real=True)
loss = (u-y)**2 / 2
assert diff(loss, u, 2) == 1 and diff(loss, u).subs(y, u-1) == 1
w = symbols('w1 w2', real=True)
h = sum(w)
assert [diff(h, a) for a in w] == [1, 1]


def mixture(scores):
    assert all(s.is_positive for s in scores)
    return sum(s * a for s, a in zip(scores, experts)) / sum(scores)


soft = mixture([exp(a*u) for a in w])
assert simplify(soft.subs({a: a+t for a in w}) - soft) == 0
assert simplify(sum(diff(soft, a) for a in w)) == 0
scores = [sigmoid((a+t)*x) for a in W]
f = mixture(scores)
z = symbols('z', positive=True)
assert [simplify(a.subs(t, log(z))) for a in scores] == [z/(3+z), 3*z/(1+3*z)]
ratio = cancel(simplify(f.subs(t, log(z))))
assert simplify(ratio - (37+15*z)/(10+6*z)) == 0
s = [simplify(a.subs(t, 0)) for a in scores]
g = [a/sum(s) for a in s]
assert s == g == [Rational(1, 4), Rational(3, 4)]
f0 = simplify(f.subs(t, 0))
df = simplify(diff(f, t).subs(t, 0))
dh = simplify(-diff(loss.subs({u: f, y: 0}), t).subs(t, 0))
assert f0 == Rational(13, 4) and df == -Rational(9, 32)
assert dh == -f0*df == Rational(117, 128) != 0
terms = [p*(a-f0) for p, a in zip(g, experts)]
rhs = sum((1-q)*v for q, v in zip(s, terms))
assert sum(terms) == 0 and rhs == df != 0

# Repair for n=2, d=d1=1, sigmoid gate, input v: A_i^2-C_i^2 is conserved for all parameters. Six gradients are
# independent at one point, so for almost all parameters no other direction is left: a law depends on neither W nor B.
v, *params = symbols('v w1 w2 a1 a2 b1 b2 c1 c2', real=True)
gate = [sigmoid(a*v) for a in params[:2]]
out = sum(p * a * b*v * sigmoid(b*v) * c*v
          for p, a, b, c in zip(gate, params[2:4], params[4:6], params[6:])) / sum(gate)
grad = [diff(out, a) for a in params]
assert all(simplify(params[i]*grad[i] - params[i+4]*grad[i+4]) == 0 for i in (2, 3))
point = dict(zip(params, (1, 2, 1, 1, 1, 3, 1, 1)))
minor = Matrix([[a.subs(point).subs(v, i).evalf(40) for a in grad[:6]] for i in (-3, -2, -1, 1, 2, 3)]).det()
assert abs(minor) > 1e-5

print('Theorem 4.7: softmax derivative 0; sigmoid f =', ratio)
print('f(0), derivative, H rate:', f0, df, dh)
print('p. 31, (173):', 0, '!=', rhs)
print('Repair (Theorems 4.2 and 4.5): A_i^2-C_i^2 conserved, 6 of 8 directions excluded by the minor', minor.evalf(3))
print('OK')
