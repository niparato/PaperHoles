from fractions import Fraction as F
from decimal import Decimal, localcontext
from math import ceil

n, T, m = 25000, 1999, 1000
L = T + 1
p = alpha = F(1, n)
q = 1-p
sigma = 2*p
rho = 1
assert 0 < alpha < 1 and 0 < m < L
assert rho == 1 / F(1)
assert 2*p*q <= sigma
# The threshold changes only if the other historical scores have no rare point.
for t in (0, m):
    for others in (0, 1):
        A = lambda count: int(t >= m or count > 0)
        assert 2*p*q*abs(A(others+1)-A(others)) <= sigma
# The exchanged calibration set loses at most the unique rare historical point.
for d in range(n, n+L+1):
    assert ceil((1-alpha)*d) == d-1
Q = q**n
assert F(9,25) < Q < F(3,8)
assert Q*q**L > F(33,100)
with localcontext() as ctx:
    ctx.prec = 60
    eps = Decimal(2*T)*Decimal(2)/Decimal(n) + 3*(Decimal(1).exp().sqrt()+1)*Decimal(T+n).ln() + Decimal('0.5')
    delta = F(1, (T+n+1)**3)
    eps_d3 = Decimal(2*m)*Decimal(2)/Decimal(n) + (Decimal(1).exp().sqrt()+1)*Decimal((T+n+1)**3).ln() + Decimal('0.5')
    assert eps < 85 and eps_d3 < m
    print('epsilon(1999) about', round(eps, 3))
    print('D.3 threshold about', round(eps_d3, 3))
    pd = Decimal(1)/Decimal(n)
    qd = 1-pd
    # Direct finite-sum lower bound from the selected-miscoverage events.
    base = sum(((1-qd**(n+t+1)) if t < m else Decimal(1))/Decimal(n+t+1) for t in range(L))/L
    bonus = sum(qd**(n+t)*(pd+qd/Decimal(n+t+1)) for t in range(m,L))*(Decimal(1)/m-Decimal(1)/L)
    assert (base+bonus)/pd > Decimal('1.069')
    # Exact distribution of selection counts, using the first rare online score.
    v = eps/(Decimal(m)-eps)
    for k in range(m-1, 0, -1):
        v = pd*eps/(Decimal(L-k)-eps)+qd*v
    rhs = 1+(1-qd**n)*eps/(Decimal(L)-eps)+qd**n*v+Decimal(9)/Decimal(T+n)
    assert rhs < Decimal('1.064')
    print('finite-sum FCR lower bound / alpha', (base+bonus)/pd)
    print('equation (8) RHS / alpha', rhs)
# Bound the FCR using N<=L and N=m on B_t (all earlier points common).
lower = F(13,16)*F(n,n+L)+F(33,200)*F(48,25)
upper = 1+F(5,8)*F(85,1915)+F(3,8)*F(85,915)+F(9,T+n)
assert lower > F(1069,1000) > F(1064,1000) > upper
# In D.3, s=-n and t=m; the sole rare point is Vs and Vt is common.
event = p*q**(n+m)
assert event > 2*delta
with localcontext() as ctx:
    ctx.prec = 20
    dec = lambda z: Decimal(z.numerator)/Decimal(z.denominator)
    print('FCR/alpha > 1.069; lower certificate', dec(lower))
    print('RHS/alpha < 1.064; upper certificate', dec(upper))
    print('D.3 event probability about', dec(event))
    print('D.3 allowed failure probability about', dec(2*delta))
    print('D.3 probability rounded about', format(dec(event), '.7f'))
    print('D.3 allowed rounded about', format(dec(2*delta), '.15f'))
    print('gap 0.005; 27000; 9/25; 3/8; 1.069; 1.064')
# Repaired bound: 1+(e-1)x <= exp(2x), and all pairs (s,t) together cost at most 1/(T+n+1).
pairs = sum(n+t for t in range(L))
assert Decimal(1).exp()-1 < 2 and pairs <= (T+n+1)**2
assert T*F(pairs, (T+n+1)**4) <= F(1, T+n+1)
print('n=25000 T=1999 m=1000 L=2000 sigma=2/25000 rho=1')
print('D.3 p. 46; Theorem 14 p. 14; Propositions 16 and 17 p. 15; 85 1915 915 26999')
print('OK')
