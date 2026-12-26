from fractions import Fraction

from sympy import Matrix, Rational, diff, expand, simplify, sqrt, symbols

print('Theorem 3.2 (p. 5), (10); p. 11, (14)-(16)')
t = symbols('t', positive=True)
s, U, V = symbols('s U V', nonnegative=True)
X = symbols('X', real=True)
Q, c, l, u = 1, 0, -1, 1
A, b = Matrix([1, t]), Matrix([-2, t/2])
x, y = 0, Matrix([0, s])
eps = Rational(1, 16)


def L(z, w):
    return Q*z**2/2 + c*z - w.dot(A*z-b)


assert Q > 0 and A.shape == b.shape == y.shape == (2, 1)
assert all(v.is_nonnegative for v in y) and l <= x <= u
for v in Matrix([*A, *b, Q, c, l, u]):
    # Affine coefficients on [0,1], including the limiting QP.
    assert diff(v, t, 2) == 0
    assert all(abs(v.subs(t, a)) <= 2 for a in (0, 1))
threshold = simplify(b[1]/A[1])
assert l <= threshold <= u and threshold == Rational(1, 2)
slack = A*threshold-b
assert all(v.is_nonnegative for v in slack) and slack[1] == 0
assert (A*x-b)[1].is_negative and (A*x-b)[1].subs(t, 0) == 0

gap = expand(L(X, y)-L(x, Matrix([U, V])))
slope = diff(gap, s)
assert diff(slope, s) == 0 and diff(slope, X).is_negative
assert slope.subs(X, threshold) == 0
# Below the threshold a nonnegative s can always exceed the target.
d = symbols('d', positive=True)
low = expand(gap.subs(X, threshold-d))
assert diff(low, s).is_positive
witness = (eps + t*V/2)/diff(low, s)
assert witness.is_positive
assert simplify(low.subs(s, witness)-eps-2*U-(threshold-d)**2/2) == 0
# At or above the threshold, test s=0.
base = gap.subs({s: 0, X: threshold, U: 0, V: 0})
assert base == Rational(1, 8)
required = simplify((base-eps)/(-diff(gap, V)))
assert simplify(required*t) == Rational(1, 8)
assert expand(gap.subs({s: 0, X: threshold+d, V: required})-eps) == 2*U+d/2+d**2/2
assert gap.subs({s: 0, X: threshold, U: 0, V: required}) == eps
# For any finite nonnegative upper bound on V, choose t in (0,1].
B = symbols('B', nonnegative=True)
small = 1/(8*(B+1))
assert small.is_positive and (1-small).simplify().is_positive
assert (required.subs(t, small)-B).simplify().is_positive
print('gap:', gap, 'threshold:', threshold, 'base:', base, 'epsilon:', eps, 'V >', required)

x0, y0 = 0, Matrix([0, 0])
tau = sigma = Rational(1, 2)
k = symbols('k', integer=True, positive=True)
product = tau*sigma*A.dot(A)
assert diff(product, t).is_positive and product.subs(t, 1) < 1
rhs = ((x-x0)**2/tau + (y-y0).dot(y-y0)/sigma - (y-y0).dot(A*(x-x0)))/(2*k)
assert simplify(rhs-s**2/k) == 0
assert rhs.subs(s, k) == k and 1 > eps/2
print('step product:', product, '(14) RHS:', rhs, '(16) target:', eps/2)

# Repair: |Q|, |A| <= R, l, u in [-R,R]^n, |y| <= R, averages of the iterates, tau = sigma = 1/(2R).
R, n, K = symbols('R n K', positive=True)
step = 1/(2*R)
assert simplify((1/step-R)/step) == 2*R**2  # (1/tau-|Q|)/sigma >= 2R^2 >= |A|^2
C = R**3*(n+sqrt(n)+1)
# (|x|^2/tau + |y|^2/sigma + 2|y'Ax|)/(2K) with |x|^2 <= n R^2 and |y| <= R.
assert simplify((n*R**2/step+R**2/step+2*R*R*sqrt(n)*R)/(2*K)-C/K) == 0


def averages(a, layers, h):
    """Averages of the iterates at t = a, exact arithmetic, step size h."""
    p, q, r = Fraction(0), Fraction(0), Fraction(0)
    total = [p, q, r]
    for _ in range(layers):
        new = max(Fraction(-1), min(Fraction(1), p-h*(p-q-a*r)))
        z = 2*new-p
        p, q, r = new, max(Fraction(0), q+h*(-2-z)), max(Fraction(0), r+h*(a/2-a*z))
        total = [total[0]+p, total[1]+q, total[2]+r]
    return [v/layers for v in total]


# The family has |Q|, |A| <= 2, so R = 2 gives one network for every t when |y| <= 2.
bound = C.subs({R: 2, n: 1})
layers = int(bound/eps)+1
worst = Fraction(0)
for a in [Fraction(0)]+[Fraction(1, 2**j) for j in range(11)]:
    p, q, r = averages(a, layers, Fraction(1, 4))
    z = max(Fraction(-1), min(Fraction(1), q+a*r))  # minimiser of L(x, (q, r)) on the box
    # The first constraint is slack, so the worst y has norm 2 on the second one.
    worst = max(worst, p*p/2+2*max(Fraction(0), a/2-a*p)-(z*z/2-q*(z+2)-r*(a*z-a/2)))
assert worst < Fraction(1, 16)
print('repair, bound of Chambolle and Pock (2016): C =', C, '; family, R = 2: C =', bound,
      'layers =', layers, 'largest gap =', round(float(worst), 4))
print('OK')
