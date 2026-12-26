from fractions import Fraction as Q
import math
import sympy as sp

z = sp.symbols('z', real=True)
f = z**4 / 4
h = sp.Rational(3, 2)*z**2 - 2*z + sp.Rational(3, 4)
for k in range(3):
    assert sp.diff(f, z, k).subs(z, 1) == sp.diff(h, z, k).subs(z, 1)
assert sp.diff(f,z,2) == 3*z**2 and sp.diff(h,z,2) == 3
assert sp.diff(f,z) == z**3 and sp.diff(h,z).subs(z,1) == 1
# Evenness gives the negative half-line. The derivatives are strictly positive
# for z > 0; hence zero is the unique local minimum.
assert sp.diff(h,z) == 3*z-2
# F' - F is concave on [1,2], positive at both endpoints;
# F' >= 1 there, hence F <= F' <= (F')^(4/3).
difference = sp.diff(h,z)-h
assert sp.diff(difference,z,2) < 0
assert difference.subs(z,1) > 0 and difference.subs(z,2) > 0
alpha, x = Q(4,3), Q(1,10)
eta_power = alpha/2 + (2-alpha)*x
beta = 1-2*x
y_power = 1-eta_power
gap_power = 2*y_power
cost_power = 1+beta
cost_epsilon = cost_power/gap_power
claimed = 2/alpha
assert (eta_power,beta,y_power,gap_power,cost_power,cost_epsilon,claimed) == (Q(11,15),Q(4,5),Q(4,15),Q(8,15),Q(9,5),Q(27,8),Q(3,2))
assert cost_epsilon > claimed
# For u=eta_t*x_t^2 <= 1/48, the exact increment factor
# ((1-u)^-2-1)/u=(2-u)/(1-u)^2 lies in [2,3].
u = sp.symbols('u', real=True)
factor=(2-u)/(1-u)**2
assert sp.simplify(sp.diff(factor,u) - (3-u)/(1-u)**3) == 0
assert factor.subs(u,0)==2 and factor.subs(u,sp.Rational(1,48)) < 3
assert Q(1,3)*Q(1,4)**2 == Q(1,48)
# Sample exact checks on several possible theorem values of s.
for s in [Q(1, 2), Q(1, 128), Q(1, 1048576)]:
    x0 = min(0.25, float(s)**0.25)
    assert x0 < 0.5 and x0**4/4 <= float(s)/2
    xt = x0
    for t in range(1000):
        eta = (1/3)*(t+1)**(-float(eta_power))
        u0 = eta*xt**2
        new = xt*(1-u0)
        inc = new**-2-xt**-2
        assert 0 < new < xt and 2*eta*(1-1e-8) <= inc <= 3*eta
        xt = new
# Costs on prescribed batches versus the proof's claimed T^beta.
for T in (100, 1000, 10000):
    n = sum((t+1)**float(beta) for t in range(1,T+1))
    assert n > T**float(beta)
    print('T =', T, 'N =', round(n, 3), 'T^(4/5) =', round(T**float(beta), 3))
print('alpha =', alpha, 'x =', x, 'eta exponent =', eta_power)
print('beta =', beta, 'y exponent =', y_power, 'gap exponent =', gap_power)
print('N exponent =', cost_power, 'cost exponent =', cost_epsilon, 'claimed =', claimed)
print('tau = 1, delta = 1/4, R = 1, L = 3, sigma = 1; u <=', Q(1,48))
print('Theorem 3.2 p. 6; Lemma 16 p. 35; equation (106) p. 39; proof p. 40')

# Every 0 < x < 1/2 with alpha = 4/3: the gap is of order T^(-2(1-eta exponent))
# and the batches sum to order T^(2-2x). The cost exponent is at least 3.
w = sp.symbols('w', positive=True)
gap_w = 2*(1-(sp.Rational(2,3)+sp.Rational(2,3)*w))
cost_w = sp.simplify((2-2*w)/gap_w)
assert sp.simplify(cost_w - 3*(1-w)/(1-2*w)) == 0
assert sp.simplify(sp.diff(cost_w,w) - 3/(1-2*w)**2) == 0
assert cost_w.subs(w,sp.Rational(1,10)) == sp.Rational(27,8) and cost_w.subs(w,0) == 3
print('cost exponent for general x = 3(1-x)/(1-2x), at x = 1/10:', cost_w.subs(w,sp.Rational(1,10)))

# Repair: restarts at t=2^k-1 with batch ceil(B(t+1)), batch b elsewhere,
# eta_t = eta0 (t+1)^(-alpha/2). Write q = 2/alpha. Besides the displayed recursion,
# r_t <= r_(t-1) + (Lo^2/b) E|x_t-x_(t-1)|^2 between restarts and r_t <= sig^2/(B 2^k)
# at a restart. The constants A, kappa, B, b below satisfy every inequality of the induction
#   a_t <= A 2^(-k/q) at t = 2^k-1,  r_t <= kappa 2^(-k) for 2^k <= t+1 < 2^(k+1).
def constants(al, tau, L, L1, Lo, sig, R, s, d):
    q = 2/al
    e0 = min(1/(2*L), R/(8*L1), R*R/(64*s))
    A = max(s/2, (8*2**(1/q)*tau**q/e0)**(1/(q-1)))
    kap = min((2*tau)**(-q)*A**q/2, 2**(-1/q)*A/e0, d*s*(1-2**(-1/q))/e0)
    return q, e0, A, kap, 2*sig**2/kap, max(1, 2*Lo**2*(4*e0*A+2*e0**2*kap)/kap)
tol = 1+1e-9
for al in (1, 1.1, 4/3, 1.5, 1.8):
    for tau, L, L1, Lo, sig, R, s, d in ((1,3,1,3,1,1,1/64,1/4), (5,.5,2,1,3,.2,.01,.01), (.1,20,7,9,.3,4,.6,.9)):
        q, e0, A, kap, B, b = constants(al, tau, L, L1, Lo, sig, R, s, d)
        for k in range(40):
            m, top = 2**k, e0*2**(-k/q)          # stage length, largest step size
            Ak, Ak1 = A*2**(-k/q), A*2**(-(k+1)/q)
            squared_steps = 4*top*(Ak+top*kap/2) # recursion summed over the stage
            assert squared_steps <= (4*e0*A+2*e0**2*kap)/m*tol
            assert sig**2/(B*m) + Lo**2/b*squared_steps <= kap/m*tol
            drift = Ak1**q/tau**q
            assert kap/m <= drift/2**q*tol                       # error below half of the drift
            assert m*top*2**(-1/q)*drift/4 >= Ak/tol             # the stage is long enough
            assert Ak1/2 + top*kap/(2*m) <= Ak1*tol              # a small gap stays small
        assert e0*kap/(1-2**(-1/q)) <= d*s*tol                   # sum of eta_t r_t <= delta s
        assert e0*L1 + math.sqrt(e0*s) <= R/4*tol                # one step moves at most R/4
print('repair: the constants satisfy every inequality of the induction')

# The repaired schedule on the example (B = b = 1): the cost times gap^(3/2) stays below 1/32.
xt, n = 0.25, 0
for t in range(2**16-1):
    n += t+1 if (t+1) & t == 0 else 1
    xt -= (1/3)*(t+1)**(-2/3)*xt**3
    if (t+2) & (t+1) == 0:
        assert n*(xt**4/4)**1.5 < 1/32
print('repair on the example: T =', t+1, 'N =', n, 'N*gap^(3/2) =', round(n*(xt**4/4)**1.5, 5))
print('OK')
