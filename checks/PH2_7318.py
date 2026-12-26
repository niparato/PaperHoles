from math import comb, prod
import sympy as s

Q, M = 8, 1
n, S = s.symbols('n S', positive=True, integer=True)
R = 4*n
phi = lam = s.Integer(1)
assert M == 1 and lam > 0 and (phi**2 * lam)**Q == 1
# One independent standard normal per core entry.
def normal(k):
    return prod(range(1, k, 2)) if k % 2 == 0 else 0

widths = [1] + [R]*(Q-1) + [1]
P, scale, paths = 0, 1, 1
for a, b in zip(widths, widths[1:]):
    sd = (a*b)**(-s.Rational(1, 4))
    assert normal(1)*sd == 0 and sd**2*normal(2) == lam/s.sqrt(a*b)
    P += a*M*b
    paths *= b
    # Conditional mean squared norm multiplier; hidden chi-squares normalized by b.
    scale *= b*sd**2*phi**2
assert scale == 1 and paths == R**7 and P == 6*R**2 + 2*R
assert R.subs(n, 1) > 1 and R.diff(n) > 0
# Paths agree only at the first internal index. Compare squared products
# after dividing each path by its standard deviation.
p = [0]*(Q+1)
r = [0, 0] + [1]*(Q-2) + [0]
assert all(0 <= i < s.sympify(w).subs(n, 1) for i, w in zip(r, widths))
joint = prod(normal(4) if p[j:j+2] == r[j:j+2] else normal(2)**2 for j in range(Q))
separate = normal(2)**(2*Q)
assert joint > separate
print('standardized squared paths: joint vs independent', joint, separate)
u = s.symbols('u', real=True)
assert (1+s.Abs(u)-s.Abs(u)).is_positive
rank = s.expand(P/(Q*M))
assert rank.is_integer and rank.is_positive and Q*M*rank == P
cp_sd = S**(-s.Rational(1, 2*Q))
assert normal(1)*cp_sd == 0 and cp_sd**2*normal(2) == lam*S**(-s.Rational(1,Q))
assert (phi*cp_sd)**(2*Q) == 1/S
print('Theorems 3.1, 3.2; Corollary 3.4; section 3.1; Definitions 2.3, 2.4')
print('R, paths, P, S:', R, paths, P, rank)
print('CPD scale exponent:', cp_sd.as_powers_dict()[S])

t = s.symbols('t', positive=True)  # inverse rank

def central(raw, k):
    return s.expand(sum(comb(k,j)*(-1)**(k-j)*raw[j] for j in range(k+1)))

tt = [prod(1+2*i*t for i in range(k))**(Q-1) for k in range(5)]
y = [normal(2*k)**(Q-1) for k in range(5)]
assert tt[1] == y[1] == 1
cp_var = central(y,2)
assert cp_var == 2186
# Only a single quadruple or two pairs survive centering the sum.
cp4 = central(y,4)*t**3 + 3*cp_var**2*(1-t)*t**2
x, v = s.symbols('x v', real=True, positive=True)
h = (1+s.erf(x/s.sqrt(2*v)))/2
density = s.exp(-x**2/2)/s.sqrt(2*s.pi)
d2 = s.simplify(h.diff(v,2).subs(v,1)/density)
assert s.expand(d2-x*(3-x**2)/4) == 0
print('h second derivative / density:', d2)
for model, var, fourth in [('TT', central(tt,2), central(tt,4)), ('CPD', cp_var*t, cp4)]:
    c = var.coeff(t,1)
    assert var.subs(t,0) == 0 and c == (14 if model == 'TT' else 2186)
    assert s.expand(fourth).as_leading_term(t).as_powers_dict()[t] == 2
    leading = c*d2.subs(x,1)/2
    assert leading > 0 and (model != 'TT' or leading == s.Rational(7,2))
    print(model, 'variance coefficient', c, 'fourth moment', s.expand(fourth).as_leading_term(t), 'CDF coefficient / density at 1', leading)

power = s.Rational(Q-1,4)
claimed = s.degree(P,n)*power
assert claimed == s.degree(paths,n)/2 == s.Rational(7,2)
for k in (1,2):  # CDF and squared integral
    actual = k*s.degree(R,n)
    assert actual < claimed and actual < k*s.degree(rank,n)
    print('P exponents (published, TT, CPD):', -power, -s.Rational(actual,s.degree(P,n)), -k)
print('claimed R exponent', -claimed)
print('OK')
