from fractions import Fraction as F
from math import log, sqrt, floor

beta, tau, delta = F(15,16), F(15,32), F(1,4)
xi, eps = F(1,16), F(1,4)
low, high, safe = F(1,16), F(15,16), F(1,8)
loss_a = (low + high)/2
values = [safe, loss_a, tau]
gs = [v-tau for v in values]
assert gs == [F(-11,32), F(1,32), 0] and gs[0] <= -eps < -xi
z = lambda q, pred: q / beta - tau if pred == 0 else -tau
assert beta*z(low,0)+(1-beta)*z(low,1) == low-tau
assert beta*z(high,0)+(1-beta)*z(high,1) == high-tau
assert z(low,0) == F(-193,480)
assert min(z(low,1),z(high,1)) == -tau
assert z(high,0) == F(17,32)
n=5120
s=2*n//5
m=n-s
radius=2*sqrt(log(1/float(delta))/(2*s))
assert s == 2048 and m == 3072 and radius < float(F(3,80))
upper=z(low,0)+F(3,80)
assert upper == F(-35,96) and upper < -xi/4
penalty=high-xi/4
assert penalty == F(59,64) and penalty > low
population=high+gs[1]
gap=population-low
assert population == F(31,32) and gap == F(29,32)
# A finite sample witness: covering and avoiding sets of half the grid.
points=[F(1,20),F(7,20),F(3,4)]
N=8
cells={floor(x*N) for x in points}
cover=cells | set(sorted(set(range(N))-cells)[:N//2-len(cells)])
avoid=set(sorted(set(range(N))-cells)[:N//2])
assert len(cover)==len(avoid)==N//2 and cells <= cover and not cells & avoid
assert sum(low if floor(x*N) in cover else high for x in points)/len(points)==low
assert sum(low if floor(x*N) in avoid else high for x in points)/len(points)==high
# Uniform Lipschitz bound for all n>=5, using radius<2 and unit spacing.
assert 2*sqrt(log(4)/4)<2
assert (high + F(17,32) + 2) - low < 4
for label, val in [('15/16',beta),('1/16',low),('1/8',safe),('15/32',tau),('1/4',delta),('11/32',-gs[0]),('1/32',gs[1]),('193/480',-z(low,0)),('5120',n),('3/80',F(3,80)),('35/96',-upper),('1/64',xi/4),('59/64',penalty),('17/32',F(17,32)),('31/32',population),('29/32',gap)]:
 print(label, '=', val)
print('OK')
