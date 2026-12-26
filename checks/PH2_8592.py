from sympy import E, exp, log, symbols, diff, simplify, limit, oo, integrate

n = symbols('N', positive=True, integer=True)
t, s = symbols('t s', real=True)
weight = n**-5 * exp(-n**4)
w = n**-5 * exp(n**4 * (t-1))
z = sum(exp(t*x) for x in (0, 1))
zn = sum(weight**y * exp(t*(x+n**4*y)) for x in (0, 1) for y in (0, 1))
assert weight.is_positive and simplify(zn-z*(1+w)) == 0
F, g = log(z), log(1+w)
G = F + g
assert simplify(diff(F,t,2)-exp(t)/z**2) == 0
assert simplify(diff(g,t)-n**4*w/(1+w)) == 0
h = diff(G,t,2)-diff(F,t,2)
assert simplify(h-n**8*w/(1+w)**2) == 0
assert diff(w,t).is_positive and w.is_positive
area = integrate(1,(t,0,1),(s,0,1))
assert area == 1
upper = w.subs(t,1)
m = symbols('m', nonnegative=True)
assert upper == n**-5
assert (1/upper-1).subs(n,m+1).expand().is_nonnegative
slope = n**4*upper
assert slope == 1/n

def D(phi):
    return phi-phi.subs(t,s)-diff(phi,t).subs(t,s)*(t-s)

assert (D(G)-D(F)-D(g)).expand() == 0
# log(1+w) <= w, |t-s| <= 1, and exp(-x) is 1-Lipschitz for x >= 0.
loss_bound = area*(upper+slope)**2
assert limit(loss_bound,n,oo) == 0
left = 1-n**-4
assert (left/(1-left)).cancel().subs(n,m+1).expand().is_nonnegative
lower = simplify(w.subs(t,left))
assert lower == n**-5/E
# Bound the numerator from below and the denominator from above.
floor = n**8*lower/(1+1)**2
assert floor == n**3/(4*E)
l2_sq = simplify((1-left)*floor**2)
peak = simplify(h.subs(t,1))
assert simplify(peak-n**3/(1+n**-5)**2) == 0
assert l2_sq == n**2/(16*E**2)
assert limit(l2_sq,n,oo) == limit(peak,n,oo) == oo
print('Theorem 3.2 (p. 4), (13) upper bound:', loss_bound)
print('(14) endpoint:', peak, 'squared L2 lower bound:', l2_sq)
print('A.5 (p. 17), (83) at (0,1) in main-text notation:')
for k in (1, 2, 4, 8):
    point = {t:0, s:1, n:k}
    a, b = [exp(-D(phi).subs(point)).evalf(30) for phi in (G,F)]
    assert 0 < a < b <= 1 and (a-b)**2 <= loss_bound.subs(n,k)
    assert h.subs(point).evalf() > 0
    print(k, a, b)
print('OK')
