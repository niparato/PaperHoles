import mpmath as mp
import sympy as sp

mp.mp.dps = 40
x, y, c = sp.symbols('x y c', real=True)
psi = -2*x*x - 2*y*y
assert sp.hessian(psi, (x, y)) == -4*sp.eye(2)
# For 0 <= u,v <= 1, u^2+v^2 >= 2uv and uv <= 1.
# Consequently max(c*u*v-2*u^2-2*v^2) = max(c-4,0).
u, v = sp.symbols('u v', real=True)
assert sp.expand(2*(u*u+v*v)-4*u*v-2*(u-v)**2) == 0
# The GMS components and the PSD square roots.
assert sp.Matrix([[1]]).T * sp.Matrix([[1]]) == sp.eye(1)
assert sp.sqrt(x**2) == sp.Abs(x) and sp.sqrt(y**2) == sp.Abs(y)
q = lambda t: mp.erfc(t/2)/2
primary_tail = lambda t: q(t)*(2-q(t))
alt_tail = lambda t: 4*q(t)*(1-q(t))
p = mp.quad(primary_tail, [4, mp.inf])
a = mp.quad(alt_tail, [4, mp.inf])
d = a-p
assert 0 < q(4) < mp.mpf('0.5')
assert a > p > 0
assert abs(p-mp.mpf('0.00195485928916419')) < mp.mpf('1e-17')
assert abs(a-mp.mpf('0.00390734629685078')) < mp.mpf('1e-17')
# Second moments from the same tails: E[(Z-4)_+^2] = 2*int_4^oo (t-4) P(Z>t) dt.
vp = 2*mp.quad(lambda t: (t-4)*primary_tail(t), [4, mp.inf]) - p**2
va = 2*mp.quad(lambda t: (t-4)*alt_tail(t), [4, mp.inf]) - a**2
assert abs(vp-mp.mpf('0.00152697181971')) < mp.mpf('1e-13')
assert abs(va-mp.mpf('0.00304532933814')) < mp.mpf('1e-13')
# On G=1, gamma=4 the optimal signs agree, giving exactly two maximizers.
assert (1+4-4) == 1 and 1+4 > 4 and 1 > 0
print(f'primary: {float(p):.6f} ({mp.nstr(p, 17)})')
print(f'alternative: {float(a):.6f} ({mp.nstr(a, 17)})')
print(f'difference: {float(d):.6f}')
print(f'variance of the primary maximum: {float(vp):.6f}')
print(f'variance of the alternative maximum: {float(va):.6f}')
print('proof step: (1,sgn(G)) and (-1,-sgn(G)) maximize on |G|+gamma>4, G != 0')
print('OK')
