import sympy as s

# Population quadratic risk for two arbitrary linear tasks and a free encoder.
a, b, d, e = s.symbols('a b d e', real=True)
a1, a2 = s.symbols('a1 a2', real=True)
u, v = s.symbols('u v', real=True)
q = s.symbols('q', nonnegative=True)
M = s.Matrix([[a, b], [d, e]])
beta = s.Matrix([u, v])
target = s.Matrix([a1, a2])
R = s.Matrix([[1, -1], [1, 1]]) / s.sqrt(2)
I = s.eye(2)
assert s.simplify(R.T * R - I) == s.zeros(2)
assert s.simplify(R.det()) == 1
residual = M.T * beta - target
loss = (residual.T * residual)[0]
weighted = loss / 2
initial = {a: R[0, 0], b: R[0, 1], d: R[1, 0], e: R[1, 1], u: 0, v: 0}
assert all(s.diff(weighted, x).subs(initial) == 0 for x in (a, b, d, e))
new_beta = -s.Matrix([s.diff(weighted, x).subs(initial) for x in (u, v)])
assert s.simplify(new_beta - R * target) == s.zeros(2, 1)
end = {a: R[0, 0], b: R[0, 1], d: R[1, 0], e: R[1, 1], u: new_beta[0], v: new_beta[1]}
assert all(s.simplify(s.diff(weighted, x).subs(end)) == 0 for x in (a, b, d, e, u, v))
error = s.simplify(R.T * new_beta - target)
source_cov = I
target_cov = s.diag(1, q)
assert error == s.zeros(2, 1)
assert (error.T * source_cov * error)[0] == 0
assert (error.T * target_cov * error)[0] == 0
assert source_cov[0, 1] == target_cov[0, 1] == 0
assert target_cov.subs(q, 2).det() > 0
# Independent label noise as in Appendix A equation (17): a third independent coordinate.
noise = s.symbols('noise', nonnegative=True)
full = s.Matrix([residual[0], residual[1], -1])
noisy_s = (full.T * s.diag(1, 1, noise) * full)[0]
noisy_t = (full.T * s.diag(1, q, noise) * full)[0]
assert all(s.expand(s.diff(noisy_s - loss, x)) == 0 for x in (a, b, d, e, u, v))
noisy_risks = [s.simplify(risk.subs(end)) for risk in (noisy_s, noisy_t)]
assert noisy_risks == [noise, noise]
angle = s.pi / 4
factor = s.simplify(s.sin(angle)**2 * abs(2 - 1))
assert factor == s.Rational(1, 2) and factor > 0
# Appendix A scalar regression, Y=Z_s, and target residual variance 2.
features = s.Matrix([s.cos(angle), s.sin(angle)])
y = s.Matrix([1, 0])
coefficient = s.simplify((y.T * source_cov * features)[0] / (features.T * source_cov * features)[0])
scalar_error = coefficient * features - y
risk_s = s.simplify((scalar_error.T * source_cov * scalar_error)[0])
risk_t = s.simplify((scalar_error.T * target_cov.subs(q, 2) * scalar_error)[0])
assert coefficient == 1 / s.sqrt(2)
assert risk_s == s.Rational(1, 2) and risk_t == s.Rational(3, 4)
assert risk_t - risk_s == s.Rational(1, 4)
for vec in (s.Matrix([1, 0]), s.Matrix([2, 0])):
    assert s.simplify(R.T * (R * vec) - vec) == s.zeros(2, 1)
print('Theorem 2.3 p. 3; Assumption 2.2; Appendix A equation (18) p. 13')
print('weights 1/2, angle pi/4, lower bound c/2, scalar coefficient 1/sqrt2, scalar gap 1/4')
print('source scalar risk', risk_s, 'target scalar risk', risk_t)
print('with label noise, equation (17) p. 13: source and target risk', noisy_risks, 'gap', noisy_risks[1] - noisy_risks[0])
print('OK')
