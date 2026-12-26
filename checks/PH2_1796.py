import math
from fractions import Fraction

D, L, N, C, m = 400, 3, 1, 2, 100
gamma, delta = 1, 0.1
A, K = -9, Fraction(1, 256)
transition = Fraction(1, 2 ** (-A))
assert transition < K < 1
assert math.isclose(math.log1p(math.exp(0)), math.log(2))
# Any multiset of m basis vectors has at most m distinct elements. Complete
# its support to a set T of size m; this representative sample needs no padding.
sample = list(range(m))
T = set(sample)
T.update(i for i in range(D) if i not in T and len(T) < m)
assert len(T) == m and set(sample) <= T
W = [(2, 0) if i in T else (0, 2) for i in range(D)]
# Equation (17): only the last input column is nonzero; its transition
# product is empty. The all-ones B and C selectors each return one.
def scores(i):
    x = [[int(t == i and k == L - 1) for k in range(L)] for t in range(D)]
    assert max(map(max, x)) == 1
    b = [sum(x[t][k] for t in range(D)) for k in range(L)]
    c = b[-1]
    return tuple(sum(W[t][cls] * c * sum(transition ** (L-1-k) * b[k] * x[t][k] for k in range(L)) for t in range(D)) for cls in range(C))
outputs = [scores(i) for i in range(D)]
assert all(outputs[i] == ((2, 0) if i in T else (0, 2)) for i in range(D))
empirical = Fraction(sum(outputs[i][1] + gamma >= outputs[i][0] for i in sample), m)
risk = Fraction(sum(y > x for x, y in outputs), D)
assert empirical == 0 and risk == Fraction(3, 4)
s = Fraction(1, 10**12)
# On the support the selector sees only zero or s. The last term in
# scores has no transitions and all earlier summands vanish for either value.
for u in (0, s):
    assert math.log1p(math.exp(u)) >= math.log(2)
    assert math.exp(A*math.log1p(math.exp(u))) < K
w_norm = math.isqrt(sum(x*x+y*y for x,y in W))
selector_norm = math.isqrt(D)
assert w_norm**2 == 4*D and selector_norm**2 == D
z = D**2 * w_norm * abs(A) * selector_norm**2 * s
assert z == Fraction('0.02304')
counts = [sample.count(i) for i in range(D)]
M = max(counts)
assert M <= m
# Monotonicity in M gives a bound valid for every sample.
def bound(M, z):
    assert N == 1 and 0 <= M <= m
    return (2*math.sqrt(2)/(gamma*m)*(1+z)
            *(1+math.sqrt(2*math.log(4*L*C*D**4*N)))*math.sqrt(M)*float(K/(K-1)**2)
            +3*math.sqrt((math.log(2/delta)+2*math.log(z+2))/(2*m)))
upper = bound(m, z)
assert bound(M, z) <= upper < risk - empirical - Fraction('0.295')
assert bound(m, 0) < upper
print('s = 10^-12, norms =', w_norm, selector_norm, 'z =', float(z))
print('positive selector RHS =', format(upper, '.7f'), 'gap excess > 0.295')
# Corrected right side of the paragraph "Repair". The selectors S_B and S_C
# have one row of ones, so their norms are both sqrt(D).
def corrected(M, s_delta, sigma0=math.log(2)):
    k, a, g0 = float(K), abs(A), w_norm * selector_norm**2
    q = ((3 + math.sqrt(2*math.log(C*D**3*N))) / (1-k)
         + 2*k*(a+1) * (sigma0 + 2*math.sqrt(D)*(s_delta+1)) / (1-k)**2)
    levels = (D**2*N**2*g0 + 2) * (a+2) * (s_delta+2)
    return (4*math.sqrt(C*N)*D**1.5*math.sqrt(M)/(gamma*m) * (g0 + 1/(D*N)**2) * q
            + 3*math.sqrt((math.log(2/delta) + 2*math.log(levels)) / (2*m)))
# Some coordinate of the last input is 1 in at least one draw, so M >= 1 for
# every sample, and the example does not contradict the corrected bound.
assert corrected(1, 0) > risk - empirical
print('corrected RHS for every sample >=', format(corrected(1, 0), '.3g'), '> gap')
# The sums over the distance n from the last input that remove L.
k = float(K)
assert math.isclose(sum(k**n for n in range(99)), 1/(1-k))
assert math.isclose(sum(n*k**n for n in range(99)), k/(1-k)**2)
assert k*math.log(1/k) <= 1-k
# At zero, the two activations used with the homogeneous contraction lemma
# have nonzero values, while every positive-homogeneous function vanishes.
assert math.exp(0) == 1 and math.log1p(math.exp(0)) > 0
print('D, m, delta =', D, m, delta)
print('K denominator, transition denominator, (K-1) denominator =', K.denominator, transition.denominator, (K-1).numerator ** 2)
print('sqrt(m), 2/delta, 2*m =', math.isqrt(m), int(2/delta), 2*m)
print('gap above upper bound =', float(risk-empirical)-upper)
print('equations 17, 19; Lemma 5 p. 18, proof pp. 20, 21, 22; Ledoux-Talagrand 1991, Theorem 4.12')
print('transition =', transition, 'K =', K, 'risk =', risk, 'empirical =', empirical)
print('uniform RHS upper bound =', format(bound(m, 0), '.10f'))
print('exp(0) =', math.exp(0), 'softplus(0) =', math.log(2), 'homogeneous value at 0 = 0')
print('OK')
