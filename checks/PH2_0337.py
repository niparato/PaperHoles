from fractions import Fraction as F
from math import log, sqrt

n = m = 10
D, d, gamma, T, eta = n*m, 1, 3, 10**6, F(1, 10)
sf, sc = 1, 100
kf, kc = F(sf, m), F(sc, D)
A = C = Abar = F(1)
Cbar = F(1, 1000)
dA = dC = F(0)
# Five clients at either mean, each with five samples on either side.
mean_sq, within_var = F(999, 1000), F(1, 1000)
assert mean_sq + within_var == C
assert Abar == A + dA and Cbar == (C + dC) / n**gamma
assert A > 0 and C > 0 and Cbar > 0 and gamma > 1
assert F(1,m) <= kf <= 1 and F(1,D) <= kc <= 1 and sf <= sc
assert 3 <= n <= D and T % n == 0 and n*T*sf == (T//n)*sc
assert 0 < eta < 2
trace_delta = (C/A*dA + dC*(1+dA/A))/A
det_delta = (1+dC/C)*(1+dA/A)
assert trace_delta == 0 and det_delta == 1
factor = 4*D-2
xlog = F(n**(gamma-1)*sf, sc)
xtrace = T*eta*C/A*(F(1,2*n**gamma*sf)-F(1,2*n*sc))
assert xlog == 1 and xtrace == 0
x = (d*log(float(xlog)) + float(xtrace) + log(float(1/det_delta)))/factor
lower_trace = T*eta*C/A*(F(1,2*3**gamma*sf)-F(1,6*sc))
L = (d*log(3**(gamma-1)) + float(lower_trace))/factor
# Check both groupings of the trace term in (12), then use (61).
upper_trace = eta*C/A*(F(1,2*D**gamma*sf)-F(1,2*D*sc))
upper_log = d*log(float(F(D**(gamma-1)*sf,sc)))
U = upper_log/factor + float(upper_trace)
inside = (upper_log + float(upper_trace))/factor
corrected = (upper_log + float(T*upper_trace))/factor
# Eq. (61) to (62): compare the two lower-bound expressions.
old = (d*log(float(F(3**(gamma-1)*sf,sc))) + float(lower_trace))/factor
assert old < L and L > inside > U > x and corrected < 0
assert abs(L - old - log(100)/398) < 1e-12
# Eq. (59): n^(gamma-1) >= gamma holds, but the condition for g'(n) > 0 does not, and (58) is negative.
need = F(gamma*sc, sf)
slope = F((gamma-1)*d, n) + T*eta*C/A*F(n**(gamma-1)*sf-gamma*sc, 2*n**(gamma+1)*sf*sc)
assert gamma <= n**(gamma-1) < need and slope < 0
def difference(k):
    """Eq. (11) with n = k and all other parameters fixed."""
    trace = T*eta*C/A*(F(1,2*k**gamma*sf)-F(1,2*k*sc))
    return (d*log(float(F(k**(gamma-1)*sf, sc))) + float(trace))/factor
assert abs(difference(3) - old) < 1e-12 and difference(n) == 0
# Equal batch sizes S, gamma = 2, squared loss: three clients with means 1, 0, -1,
# each with points at its mean plus and minus 1/sqrt(3), so A = 1 and Delta_A = 0.
n2, g2, Cbar2 = 3, 2, F(1, 3)
C2 = F(1 + 0 + 1, n2) + Cbar2
dC2 = n2**g2*Cbar2 - C2
trace1, det2 = dC2, 1 + dC2/C2
assert C2 == 1 and dC2 == 2
# The logarithms cancel in (11) and in (12); the other terms are in units of T*eta/S.
assert n2**(g2-1) == 3**(g2-1) == det2
gap2 = (F(1,2*n2**g2)-F(1,2*n2))*C2 + F(1,2*n2**g2)*trace1
low2 = (F(1,2*3**g2)-F(1,6))*C2 + F(1,2**(g2+1))*trace1
assert gap2 == 0 and low2 == F(5, 36)
assert Cbar2 == C2/n2  # equal stationary covariances (45) and (47), so (49) also gives 0
# Equal batch sizes: the changed lower bound on a grid, w = T*eta/S, c = tr(C A^-1), t = tr(Delta_1).
for g in (1.01, 1.5, 2, 3, 6):
    assert 3**(g-1) > g
    for k in (3, 4, 5, 10, 100, 10**4):
        for w in (0.01, 1, 100, 10**5):
            for c in (0, 0.1, 1, 50):
                for t in (-3, -0.5, 0, 0.5, 3):
                    value = (g-1)*log(k) + w*c*(k**-g - 1/k)/2 + w*t*k**-g/2
                    bound = (g-1)*log(3) + w*c*(3**-g - 1/3)/2 - w*abs(t)*3**-g/2
                    assert value >= bound - 1e-9*(1 + abs(bound))
for label, value in [('10', n), ('100', D), ('1000', 1000), ('999', 999), ('10^6', T), ('1/10', str(eta)), ('1/1000', str(Cbar)), ('10^7', n*T*sf), ('11', 11), ('12', 12), ('23', 23), ('56', 56), ('58', 58), ('59', 59), ('61', 61), ('62', 62), ('398', factor)]:
    print(label, value)
print('n^(gamma-1)', n**(gamma-1))
print('gamma*S_Cen/S_Fed', need)
print('(11) at n = 3', f'{difference(3):.8f}')
print('(11) at n = 10', f'{difference(n):.8f}')
print('equal batch sizes, in units of T*eta/S: (11)', gap2, 'lower bound', low2)
print('X', x)
print('L', f'{L:.8f}')
print('upper trace', f'{float(upper_trace):.8f}')
print('U', f'{U:.8f}')
print('U with trace in numerator', f'{inside:.8f}')
print('lower bound in (61)', f'{old:.8f}')
print('increase from (61) to (62)', f'{L-old:.8f}')
print('upper bound in (61)', f'{corrected:.8f}')
print('OK')
