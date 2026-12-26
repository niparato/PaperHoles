import math
from fractions import Fraction

# Gaussian prior and the constants used in the example.
d = 2
m = Fraction(1, 10)
cv = cd = 1
K = 3
eps = Fraction(1, 10000000)
lam = Fraction(1, 1000000000000)
alpha = float(eps) / (16 * (K * math.sqrt(math.pi) + 1))
mu = alpha / math.sqrt(math.pi)
delta = mu / math.hypot(float(m), mu)
c = float(m) / math.hypot(float(m), mu)
c15 = 1 / math.sqrt(8 * math.pi)
L = math.ceil(4*d*(float(m)+1)**2*(1+c*c)/c15**2)
# A permissible choice of the unspecified constants in the paper's definition of lambda.
d15 = math.sqrt(float(lam)*4*d*(K*math.sqrt(math.pi)+1)**2*8*math.pi)
d16 = 1/(2*K*math.sqrt(math.log(2)))
c16 = 100
assert d15 < min(d16, 1/c16, 0.001)
assert abs(min(1, min(d15,d16,1/c16)**2/(8*math.pi)/(4*d*(K*math.sqrt(math.pi)+1)**2))-float(lam)) < 1e-25
# The standard Gaussian fourth moment gives the Lemma 15 bound for d15 < .001:
# E[X Phi(hX)] >= h/sqrt(2pi) * (1-h^2 E[X^4]/6).
# The tail bound gives E[X^4] <= 4 K^4.
assert 1-0.001**2*(4*K**4)/6 > 0.5
# Lemma 16: Cauchy-Schwarz and Gaussian CDF Lipschitzness, with its
# probability denominator at least 1/8, give coefficient 16*K^2/sqrt(2pi).
assert 16*K*K/math.sqrt(2*math.pi) < c16
halfspace = 0.5*math.erfc(1.1/math.sqrt(2))
assert halfspace > float(eps)
assert cv == 1 and cd == 1 and K >= 3
# Sub-Gaussian tail: |N(m,1)| <= via Chernoff 2 exp(-(t-.1)^2/2)
# for t >= 1, and the RHS with K=3 exceeds 1 below 1.
assert 2*math.exp(-1/9) > 1 and (1-0.1)**2/2 > 1/9
assert delta > 0 and delta**2 < float(lam) and L*delta**2 < float(lam)
# Symmetry (X,R0)->(-X,-R0) fixes R1, so E[X|sign R1]=0.
# Integrate the positive branch of the proof's random-direction expectation.
import mpmath as mp
mp.mp.dps = 40
A = mp.mpf(eps.numerator)/eps.denominator/(16*(3*mp.sqrt(mp.pi)+1))
M = A/mp.sqrt(mp.pi)
D = M/mp.sqrt(mp.mpf('0.1')**2+M**2)
C = mp.mpf('0.1')/mp.sqrt(mp.mpf('0.1')**2+M**2)
Phi = lambda z: (1+mp.erf(z/mp.sqrt(2)))/2
phi = lambda z: mp.exp(-z*z/2)/mp.sqrt(2*mp.pi)
q = lambda x: (1-A)/2+A*Phi(x)
h = L*D/mp.sqrt(L*(1+C*C))
den = mp.quad(lambda x: phi(x)*(q(x)*Phi(h*x)+(1-q(x))*Phi(-h*x)), [-mp.inf, 0, mp.inf])
num = mp.quad(lambda x: phi(x)*x*(q(x)*Phi(h*x)-(1-q(x))*Phi(-h*x)), [-mp.inf, 0, mp.inf])
proof_rhs = num/den
# Lemma 8 puts all of m on Psi=0. Cauchy-Schwarz gives a uniform
# positive probability bound without choosing a particular selector f.
prob_lower = m**2 / (1 + m**2)
assert 0 < prob_lower < 1
# For each bit, sum over the two possible signs of R0 given X=x.
# R0 is independent of the first coordinate and stored noises by thinning.
for bit_sign in (-1, 1):
    def weight(x):
        return q(x)*Phi(bit_sign*h*x)+(1-q(x))*Phi(-bit_sign*h*x)
    mass = mp.quad(lambda x: phi(x)*weight(x), [-mp.inf, 0, mp.inf])
    post2 = mp.quad(lambda x: x*phi(x)*weight(x), [-mp.inf, 0, mp.inf])/mass
    assert 0 < mass < 1 and mp.almosteq(post2, 0)
    b2 = post2/mp.sqrt(mp.mpf('0.1')**2+post2**2)
    assert abs(b2) < 2*D and b2**2 <= float(lam) and mp.almosteq(abs(b2), 0)
    # Psi=0: warm-up and Algorithm 5 both play e1, then L plays of a_s.
    g22 = L*D**2
    assert g22 < mp.mpf(lam.numerator)/lam.denominator
    print('bit sign', bit_sign, 'G22', g22, 'next normalization denominator', abs(b2))
print('Theorem 13, lines 13-14; proof pp. 35-36; P(Psi=0) >=', prob_lower)
assert proof_rhs > 0 and 0 < 2*delta
print('proof step: left = 0, right about', mp.nstr(proof_rhs, 8))
print('Proposition 12, p. 9; Lemma 15, Lemma 16, p. 21; Algorithm 6')
print('0.1 =', float(m), '1.1 =', 1.1, '16 =', 16)
print('10000000 =', eps.denominator, '1000000000000 =', lam.denominator)
print('100 =', c16, '0.001 =', 0.001)
print('halfspace probability about', halfspace)
print('alpha =', alpha, 'mu =', mu, 'delta =', delta, 'L =', L)
print('L delta squared =', L*delta**2, 'right side =', 2*delta, 'left side = 0')
print('Rounded values:', f'{delta:.2e}', f'{L*delta**2:.2e}', f'{2*delta:.2e}', f'{halfspace:.3f}', mp.nstr(proof_rhs, 3))

# Repair: three blocks with the bits B_i; the bit is reversed in block U, uniform on 1, 2, 3.
# With g = P(R>0 | l*), P(B_i=1 | l*) = (1+g)/3 in every block (affine in g, so two values of g suffice),
# and B_i takes both values within the three blocks of every run.
for g in (Fraction(0), Fraction(1)):
    for i in range(3):
        assert sum(Fraction(1, 3)*(1-g if i == u else g) for u in range(3)) == (1+g)/3
for bit in (0, 1):
    for u in range(3):
        assert {1-bit if i == u else bit for i in range(3)} == {0, 1}
# Doubling: |C|/2 over the norm bound 3K sqrt(pi), with C >= rho*cv/(2 sqrt(2pi)), is rho*cv/(n12*sqrt(2)*pi*K),
# where rho = sqrt(L/(1+sum c_k^2))*|P a| >= gamma*|P a|; the factor 2 gives gamma = n24*sqrt(2)*pi*K/cv.
n12 = 2 * 3*mp.sqrt(mp.pi) * 2*mp.sqrt(2*mp.pi) / (mp.sqrt(2)*mp.pi)
n24 = 2*n12
assert mp.almosteq(n12, 12) and mp.almosteq(n24, 24)
gamma = n24*mp.sqrt(2)*mp.pi*K/cv
# C = Cov(X', Phi(rho X')) >= rho/sqrt(2pi) * (Var X' - rho^2 (E X'^4 + |E X'| E|X'|^3)/6), and the tail bound gives
# E X'^4 <= 4K^4, E|X'|^3 <= 1.5 sqrt(pi) K^3, |E X'| <= K sqrt(pi). For rho^2 <= cv/(3K^4) less than half of
# Var X' >= cv is lost; rho^2 <= (gamma^2+1)*lambda, so this holds for lambda <= lam_max.
assert (4 + mp.mpf('1.5')*mp.pi)/6/3 < 0.5
lam_max = cv/(3*K**4*(gamma**2+1))
lam_mp = mp.mpf(lam.numerator)/lam.denominator
assert lam_mp <= lam_max
# The example with these blocks (p = 1/2, E X' = 0): first vector passed on, then one call of Algorithm 6.
def component(cov):
    y = cov/mp.mpf('1.5')
    return y/mp.sqrt(mp.mpf('0.1')**2+y**2)
first = component(mp.quad(lambda x: x*phi(x)*q(x), [-mp.inf, 0, mp.inf]))
assert 0 < first <= mp.sqrt(lam_mp)
c1sq = 1-first**2
L_new = mp.ceil(gamma**2*(1+c1sq))
rho = mp.sqrt(L_new/(1+c1sq))*first
cov_new = mp.quad(lambda x: x*phi(x)*Phi(rho*x), [-mp.inf, 0, mp.inf])
assert cov_new >= rho*cv/(2*mp.sqrt(2*mp.pi))
second = component(cov_new)
smallest = 1-mp.sqrt(1-second**2)   # smallest eigenvalue of e1 e1' + v v' for the unit vector v passed on
assert second >= 2*first and second > mp.sqrt(lam_mp) and smallest >= lam_mp
print('Repair: 12 =', mp.nstr(n12, 6), '24 =', mp.nstr(n24, 6), 'gamma =', mp.nstr(gamma, 8), 'lambda bound =', mp.nstr(lam_max, 6))
print('Example with the three blocks: component', mp.nstr(first, 6), 'then', mp.nstr(second, 6), 'smallest eigenvalue', mp.nstr(smallest, 6))
print('Lemma 14, Proposition 11, Appendix K')
print('OK')
