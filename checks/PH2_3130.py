from fractions import Fraction as F
from math import exp, sqrt

# Parameters and the exact endpoints obtained by solving f(x) <= epsilon.
d = R = L = 1
sigma, eps = F(2), F(1, 4)
radius2 = (1 + eps)**2 - 1
assert radius2 == F(9, 16)
radius = F(3, 4)
assert radius * radius == radius2
plus = (1 - radius, 1 + radius)
minus = (-1 - radius, -1 + radius)
assert plus == (F(1, 4), F(7, 4))
assert minus == (F(-7, 4), F(-1, 4))
assert minus[1] < plus[0]
assert R == 1 and L == 1 and d == 1
# f'' = (1+(x-a)^2)^(-3/2) > 0 and |f'| < 1 for all x.
# The zero-response event has probability at least 1-Qq by Bernoulli.
Q = 100
q = F(1, 10000)
assert Q * q == F(1, 100)
zero_bound = 1 - Q*q
success_bound = 1 - zero_bound/2
gap = F(2, 3) - success_bound
assert zero_bound == F(99, 100) and success_bound == F(101, 200)
assert gap == F(97, 600) and gap > 0
# At x=0, f_+'(0)=-1/sqrt(2). A nonzero response is outside E.
g = -1/sqrt(2)
assert abs(g) < 1 and abs((1/float(q)-1)*g) > float(sigma)
assert abs(-g) > 0.5
conditional_probability = 1
hoeffding = 2*exp(-Q*(0.5**2)/(2*float(sigma)**2))
assert conditional_probability > hoeffding
# E[O] = q*(g/q)+(1-q)*0 = g; exceptional mass is q.
assert q * (1/q) == 1
for s in ['d=R=L=1, sigma_I=2, epsilon=1/4',
          '[-7/4,-1/4], [1/4,7/4]',
          'Q=K=100, q=delta=1/10000, t=1/2',
          f'99/100={float(zero_bound):.2f}',
          f'101/200={float(success_bound):.3f}',
          f'2/3 - 101/200 = {gap}',
          f'2e^(-25/8) = {hoeffding:.4f}']:
    print(s)
print('OK')
