from fractions import Fraction as F
import mpmath as mp

mp.mp.dps = 50
t = F(1, 1000)
x0 = t*t
p = (F(1,2)-t, F(1,2)+t, F(0))
def q(x): return (F(1,2)-2*x, F(1,2)+x, x)
def dot(a,b): return sum(u*v for u,v in zip(a,b))
def m(x): return mp.mpf(x.numerator)/x.denominator
costs = [(F(1),F(0),F(1)), (F(3,4),F(1),F(0)), (F(0),F(0),F(1))]
rewards = [(F(1),F(1),F(0)), (t,t,F(0))]
d = (1-2*t, F(7,4)+t/2, 4*t)
assert all(0 <= a <= 1 for vec in costs+rewards for a in vec)
assert all(2*dot(p,c) <= bound for c,bound in zip(costs,d))
# The first two constraints imply a <= 1/2-t-z and a >= 1/2-t-4z;
# reward is maximized precisely at z=0, then both fix a.
assert 2*dot(p,rewards[0]) == 2 and 2*dot(p,rewards[1]) == 2*t
# F'(x) = 2 p_a/(1/2-2x) - p_b/(1/2+x), positive
# because its numerator is 1/2-3t+4x.
assert F(1,2)-3*t+4*x0 > 0
qx = q(x0)
D = sum(m(a)*mp.log(m(a)/m(b)) for a,b in zip(p,qx) if a)
delta = 8*D
lo = m(t)-delta/2
hi = 2*m(t)+delta/2
assert m(x0) < lo < hi < mp.mpf(1)/8
# q(x) is feasible exactly on [lo,hi]; it itself is feasible in adaptation.
assert 2*dot(q(t),costs[0]) <= d[0] and 2*dot(q(t),costs[1]) <= d[1] and 2*dot(q(t),costs[2]) <= d[2]
assert delta > 0
# Bernoulli data processing and log(u)>=1-1/u imply K>=x/2-z.
# The two adaptation constraints imply 10K<=3z+5delta/2.
lower = (1+m(t))*5*(m(t)-delta)/13
assert lower > delta
violation = m(2*(t-x0))
assert violation > delta
print('t = 1/1000; gamma = 1/2; alpha = 1; epsilon = 0')
print('x0 = 1/1000000; p* = (0.499, 0.501, 0)')
print('D =', format(float(D), '.14f'))
print('8D =', format(float(delta), '.10f'))
print('G lower bound =', mp.nstr(lower, 6))
print('Lemma 8 cost excess =', mp.nstr(violation, 12))
print('feasible x interval =', mp.nstr(lo, 12), mp.nstr(hi, 12))
print('coefficients: 3/4 7/4 1/8 10 13 5/2')
print('OK')
