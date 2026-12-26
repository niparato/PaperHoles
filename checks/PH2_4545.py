import sympy as s

print('Theorems 4.1, 4.3; B.1 pp. 26, 28, 29')
d = 1000
m = n = sigma = alpha = 1
l1, l2, eta, var = map(s.Rational, ('0.1', '0.01', '1/3', '0.01'))
assert alpha > 0 and eta > 0 and var > 0
assert s.Rational('0.01') <= l1 <= s.Rational('0.1')
assert s.Rational('0.001') <= l2 <= s.Rational('0.01')
print(d, d+1, float(l1), float(l2), eta, float(var))
x, v, y = s.symbols('x v y', real=True)
# v represents any one of d identical separable coordinates.
loss = 1 + (x**2 + v**2)/2 - y*s.sin(x)
p = {-1: s.S.Half, 1: s.S.Half}
assert sum(p.values()) == 1 and min(p.values()) > 0
risk = sum(w*loss.subs(y, b) for b, w in p.items())
gap = s.expand(risk-loss)
assert gap == y*s.sin(x)
H = s.hessian(loss, (x, v))
h = H[0, 0]
assert H == s.diag(1+gap, 1)
for b in p:
    # Exact extrema in sin(x); Hoeffding proxy is half the range width.
    ends = [gap.subs({y:b, s.sin(x):u}) for u in (-1, 1)]
    assert 1-max(ends) >= 0 and 1+min(ends) >= 0 and 1+max(ends) <= 2
    assert max(map(abs, ends)) <= sigma
trace = h+d
penalty = l1*trace + l2*s.sqrt(h**2+d)
assert s.diff(loss+penalty, v) == v
at_zero = {x:0, v:0}
assert trace.subs(at_zero) == d+1
assert s.simplify(penalty.diff(x).subs(at_zero)-y*(l1+l2/s.sqrt(d+1))) == 0
shift = -eta*(loss+penalty).diff(x).subs(at_zero)
a = shift.subs(y, 1)
assert s.simplify(shift-a*y) == 0 and 0 < a < s.pi/2
# E exp(i xi_x) for centered Gaussian noise.
cf = s.exp(-var/2)
gen = s.simplify(cf*sum(w*gap.subs(x,shift).subs(y,b) for b,w in p.items()))
assert s.simplify(gen-cf*s.sin(a)) == 0
entropy = -sum(w*s.log(w) for w in p.values())
R_min = l1*d  # h and Frobenius norm are nonnegative
factor = 1+alpha*R_min
scale = s.Rational(2*sigma**2, n*m)
required = gen**2/scale
allowed = entropy/factor
bound = s.sqrt(scale*allowed)
assert required > allowed and gen-bound > s.Rational('0.1767')
print('a:', a, 'exponent:', float(-var/2))
print('entropy:', entropy, 'R lower:', R_min, 'factor lower:', factor)
print('gap, bound, difference:', *(f'{float(z):.8f}' for z in (gen,bound,gen-bound)))
print('difference > 0.1767; I_true required vs allowed:', float(required), float(allowed))
# Random tasks with one constant label, m = 1: a dataset is k copies of that label.
# Its mean loss is the loss itself, so the step, the gap and the entropy do not change.
k = 17
assert s.expand(sum(loss for _ in range(k))/k-loss) == 0
bound1 = s.sqrt(s.Rational(2*sigma**2, k)*entropy)
assert gen > bound1
print('constant labels, n =', k, 'gap, Eq. (1):', f'{float(gen):.8f}', f'{float(bound1):.8f}')
print('OK')
