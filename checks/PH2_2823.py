from fractions import Fraction as Q

print('Theorem 4.1, Corollary 4.2, Assumptions 4.1 and 4.2; pp. 25, 26, 29, 30, 31; (17), (31)')
tau, T = 1024, 16384
eta, lam = Q(1, 2**17), Q(1, 10**6)
eta_c, eta_s = tau * eta, eta
L = dc = ds = 1
vc, vs = 0, 1
limits = Q(1, 64*L*(tau+2*ds)), Q(1, 16*L*tau*dc)
assert 0 < eta_c/tau == eta_s == eta <= min(limits) and lam > 0
print(tau, T, 'eta=2^-17, lambda=10^-6; 64 and 16 give limits', *limits)

signs = (-1, 1)
def F(c, s, z):
    return Q(c*c + (s-z)**2, 2)

def f(c, s):
    return sum(F(c, s, z) for z in signs)/len(signs)

# Quadratics: recover gradient affine coefficients from three points.
def grad(loss, c, s, u):
    h = lam*u
    return ((loss(c+h, s)-loss(c-h, s))*u/(2*lam),
            (loss(c, s+h)-loss(c, s-h))*u/(2*lam))

assert f(0, 0) == Q(1, 2)
for c, s in [(0, 0), (1, 0), (0, 1)]:
    assert grad(f, c, s, 1) == (L*c, L*s)  # positive identity Hessian
    for z in signs:
        for u in signs:
            gc, gs = grad(lambda x, y: F(x, y, z), c, s, u)
            assert (gc, gs) == (c, s-z)
            assert (gc-c)**2 <= vc and (gs-s)**2 <= vs
assert sum(signs) == 0 and sum(z*z for z in signs) == len(signs)

a = (1-eta)**tau
V = (1-a)/(1+a)
assert 0 < a < 1 and V*(1-a*a) == (1-a)**2
# Bound a^(2T) by repeated squaring with upward rounding.
scale = 10**60
upper = a
power = 1
while power < 2*T:
    upper = -((-upper**2 * scale)//1) / Q(scale)
    power *= 2
assert power == 2*T and upper < Q(1, 10**40)
B = (16*eta*L*(eta*tau*L+1)*ds*vs + 8*eta*tau*L*dc*vc
     + 4*L**2*((eta*tau*L)**2+Q(1, 4))*lam**2*ds**3 + L**2*lam**2*dc**3)
print('enlarged RHS', f'{float(B):.15f}')
for tail in (0, upper):
    final = V*(1-tail)
    shorter = V*(1-(1-tail)/(T*(1-a*a)))
    lhs = shorter + final/T
    rhs = B - 2*final/(eta*tau*T)
    assert final > 0 and lhs > shorter > 31*B > B > rhs
    print('shorter, ratio, (8) LHS, RHS:', *(f'{float(x):.12f}' for x in (shorter, shorter/B, lhs, rhs)))
# Eq. (7) with unit global rate has the same innovation variance.
assert (2-a)**2 > a*a and (-(1-a))**2 == (1-a)**2

# First round, sample +1; changing sign negates both sums.
G = (1-a)/eta
D = tau-G
left, right = G**2, 2*D**2 + 2*tau*vs
assert left > right and tau**2*vs > tau*vs
print('p. 26:', f'{float(left):.2f}', f'{float(right):.2f}')

# Changed bound: (ds+tau)*vs in the second term. Constants of the one-round estimate,
# divided by eta*tau, with p = eta*L*tau <= q = eta*L*(tau+2*ds) <= 1/64, r = eta*L*tau*dc <= 1/16.
# H = sample gradient at the start of the round, E|H|^2 <= |grad_s f|^2 + vs, b = L*lam*ds^(3/2)/2.
# Young weights 5/4 in both inner products; |x+y|^2 <= (9/8)|x|^2 + 9|y|^2 for the server step.
p = q = Q(1, 64)
r = Q(1, 16)
drift = 1/(1-4*p*q)                 # L^2 sum_i E|s_i-s|^2 / tau <= drift*(2pq E|H|^2 + (10/3)p^2 b^2)
w = 1 + 2*p*(Q(4, 5)+2*r)           # the client estimate uses the moved server parameter
kd = w*Q(81, 64)                    # coefficient of eta*L*ds*E|H|^2
kt = w*Q(9, 16) + (Q(4, 5)+9*q*w)*drift*2*q  # coefficient of eta*L*tau*E|H|^2
assert 4*kd <= 16 and 4*kt <= 16    # noise <= 16 eta L (ds+tau) vs
assert Q(3, 8)-max(kd/2, kt)*q >= Q(1, 4) and Q(3, 8)-2*r >= Q(1, 4)  # gradient terms absorbed
assert Q(4, 5)+w*Q(81, 8)*p+(Q(4, 5)+9*q*w)*drift*Q(10, 3)*p**2 <= 1 and Q(4, 5)+p <= 1  # lambda terms
assert lhs < rhs + 16*eta*L*(eta*tau*L+1)*tau*vs  # the example satisfies the changed bound
print('changed bound: noise <= eta*L*(', f'{float(4*kd):.3f}*ds + {float(4*kt):.3f}*tau', ')*vs')
print('OK')
