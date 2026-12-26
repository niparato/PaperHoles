from fractions import Fraction as F


labels = (1, 2)
y = 1
experts = ((1, 0), (1, 0))
n, ne = len(labels), len(experts)
slopes = (-3, 1, 0, 0)
assert n >= 2 and ne >= 2 and y in labels and len(slopes) == n + ne


def winner(scores):
    return scores.index(max(scores)) + 1


costs = tuple(int(winner(g) != y) for g in experts)
assert costs == (0, 0)
losses = tuple(int(i != y) for i in labels) + costs
coef = sum(costs) + 1 - ne
assert coef == -1


def psi(u):
    return (1 - u)**5


def surrogate(p, f=psi):
    a = p[y-1]
    return coef*f(a) + sum((1-c)*f(a+b) for c, b in zip(costs, p[n:]))


# On [0,1], 1-u decreases from 1 to 0 and the fifth power increases.
assert psi(0) == 1 and psi(1) == 0
# The two signs of t give all strict orderings, independent of s.
negative = tuple(-v for v in slopes)
assert negative.count(max(negative)) == slopes.count(max(slopes)) == 1
left, right = winner(negative), winner(slopes)
assert left == y and losses[left-1] == 0
assert winner((0,)*(n+ne)) == y
# Softmax concentrates at the unique top score on each ray.
limits = [surrogate(tuple(int(i == k) for i in range(1, n+ne+1)))
          for k in (left, right)]
assert limits == [0, 1]
# For t <= 0 the true weight dominates each weight, including at t=0.
floor = F(1, len(slopes))
assert all(negative[y-1] >= v for v in negative)
assert all(1-c >= 0 for c in costs)
bound = coef*psi(floor)
weights = tuple(F(2)**v for v in slopes)
p = tuple(w/sum(weights) for w in weights)
assert sum(p) == 1 and all(v > 0 for v in p) and p[2] == p[3]
value = surrogate(p)
assert value == -(1-p[0])**5 + 2*(1-p[0]-p[2])**5
assert value < bound < min(limits)
# Continuity gives attainment; the bound excludes all t <= 0.
assert value < 0 and right == 2 and losses[right-1] == 1
# With linear Psi the coefficients of p_i are the losses of the actions.
assert tuple(surrogate(tuple(int(i == k) for i in range(n+ne)), lambda u: 1-u)
             for k in range(n+ne)) == losses
print('Theorem 3.2, Theorem 3.4, Definition 2.2, Appendix B.2 p. 18')
print('weights:', *weights, 'probabilities:', *p)
print('floor:', floor, 'bound:', bound, 'limits:', *limits)
print('surrogate:', value, '< 0; deferral risk:', losses[right-1], 'vs', losses[left-1])
print('OK')
