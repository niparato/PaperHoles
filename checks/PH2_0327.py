from fractions import Fraction as Q

# Check the horizon-dependent family symbolically through bounds, and its T=3 instance.
T = 3
d = Q(1, 600*T)
R, G, mu, Mf, Lf, Mg, Lg = map(Q, (2, 1, 1, 1, 6, 4, 5))
cap = Lf*R/G
mud = G**2/(4*R**2*(Mf+cap*Mg))
safe, danger = mu/Lg**2, 2/mud
cs = [-Q(3, 2), -Q(1, 2), Q(1, 2)]
def f(x): return (x-5)**2/2
def g(t, x): return 2*x*x-x-1+cs[min(t-1, 2)]*d
def u(lam): return min(Q(1), (5+lam)/(1+4*lam))
def dual(t, lam):
    x = u(lam)
    return f(x)+lam*(g(t, x)+d)

assert R == 2 and max(abs(-1-5), abs(1-5)) == Lf
assert max(abs(4*(-1)-1), abs(4*1-1)) == Lg
assert 2*Q(1, 4)**2-Q(1, 4)-1+max(cs)*d <= -G
assert min(g(t, Q(-1)) for t in (1, 2, 3)) > 0
assert all(abs(cs[i]-cs[i-1])*d <= d for i in (1, 2))
assert d*T == Q(1, 600) and g(1, Q(1))+d < 0
assert f(Q(1)) < f(Q(-1)) and 5 > 1
assert cap == 12 and mud == Q(1, 784)
assert safe == Q(1, 25) and danger == 1568
lam = Q(0)
rows = []
for t in (2, 3):
    s = g(t-1, u(lam))+d
    step = safe if s <= 0 else danger
    lam = max(Q(0), lam+step*s)
    x = u(lam)
    rows.append((s, lam, x, g(t, x)))
assert rows == [(-d/2, Q(0), Q(1), -d/2), (d/2, 784*d, Q(1), d/2)]
assert 784*d == Q(98, 225) < Q(4, 3)
assert rows[1][3] == Q(1, 1200*T) == Q(1, 3600) > 0
assert all(u(z) == 1 and g(2, u(z)) >= -G/2 for z in (Q(0), Q(1, 2), Q(1)))
assert all(dual(2, z) == 8+z*d/2 for z in (Q(0), Q(1, 2), Q(1)))
gap = dual(2, Q(1, 2))-(dual(2, Q(0))+dual(2, Q(1)))/2
assert gap == 0 and gap < mud/8 == Q(1, 6272)
print('600 12 784 1/784 1/25 1568 4/3 98/225 1200 1/3600 1/600 1/4 1/6272')
print('delta =', d, 'rows =', rows, 'dual midpoint gap =', gap)
print('OK')
