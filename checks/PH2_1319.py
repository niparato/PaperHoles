from fractions import Fraction as F

# Evaluate the Bellman equations and their policy derivatives exactly.
g = F(1, 2)
x = F(1, 2)
p = [[F(1, 2), F(1, 2)], [F(3, 4)-x/2, F(1, 4)+x/2]]
r = [F(0), F(1)]
a, b = 1-g*p[0][0], -g*p[0][1]
c, d = -g*p[1][0], 1-g*p[1][1]
det = a*d-b*c
v = [(d*r[0]-b*r[1])/det, (a*r[1]-c*r[0])/det]
assert all(v[s] == r[s]+g*sum(p[s][j]*v[j] for j in range(2)) for s in range(2))
q = [[r[s]+g*sum(p[s][j]*v[j] for j in range(2)) for _ in range(2)] for s in range(2)]
adv = [[q[s][action]-v[s] for action in range(2)] for s in range(2)]
assert all(z == 0 for row in adv for z in row)
# Derivative of the softmax at equal logits, then the transition row.
dx = x*(1-x)
dp = [-dx/2, dx/2]
source = g*sum(dp[j]*v[j] for j in range(2))
dv = [-b*source/det, a*source/det]
# Discounted occupancy starting from state zero: rho (I-gP)^-1.
occupancy = [d/det, -b/det]
transition_contribution = occupancy[1]*source
rhs = sum(occupancy[s]*sum(F(1, 2)*adv[s][act] for act in range(2)) for s in range(2))
assert dv[0] == transition_contribution and rhs == 0 and dv[0] != rhs
assert sum(occupancy[s]*r[s] for s in range(2)) == v[0]
assert all(sum(row) == 1 and all(F(1, 4) <= z <= F(3, 4) for z in row) for row in p)
# The full policy range x in [0,1] gives these bounds and affine derivatives.
endpoints = [F(3, 4), F(1, 4), F(1, 4), F(3, 4)]
assert min(endpoints) == F(1, 4) and max(endpoints) == F(3, 4)
assert max(r) == 1 and 0 < g < 1 and dx > 0
assert v == [F(1, 2), F(3, 2)] and occupancy[1] == F(1, 2)
assert dx == F(1, 4) and dp[1] == F(1, 8)
assert dv[0] == F(1, 32)
print('theta_11 derivative =', dv[0], '; transition contribution =', transition_contribution)
print('OK')
