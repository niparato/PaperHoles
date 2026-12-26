from fractions import Fraction as F
from itertools import product

# 1. The one-state counterexample.
n_actions = (3, 2)
gamma = F(1, 2)
rewards = ((1, 1, 1), (1, 1))
costs = ((2, 2, 2), (0, 0))
thresholds = (1, 1)
states = (0,)
transition = {a: (F(1),) for a in product(*(range(n) for n in n_actions))}
assert len(states) == 1 and all(n > 0 for n in n_actions)
assert 0 <= gamma < 1 and all(sum(p) == 1 and min(p) >= 0 for p in transition.values())
assert len(transition) == n_actions[0] * n_actions[1]
assert all(len(rewards[i]) == len(costs[i]) == n_actions[i] for i in range(2))
# Finite domains and ranges and probability simplices are compact; the singleton
# kernel is the product of its singleton state-action components.
assert all(isinstance(x, int) for row in rewards + costs for x in row)
factor = 1 / (1 - gamma)
returns = [[factor * r for r in row] for row in rewards]
total_costs = [[factor * c for c in row] for row in costs]
intercepts = returns[0]
slopes = [F(thresholds[0]) - c for c in total_costs[0]]
assert len(set(intercepts)) == len(set(slopes)) == 1
assert intercepts[0] == 2 and slopes[0] == -3
assert all(c == 4 and c - thresholds[0] == 3 for c in total_costs[0])
# The identical negative slopes prove the infimum is -infinity, so the
# multiplier argmin and hence the union defining Psi are empty for every profile.
assert max(slopes) < 0
for lam in (F(0), F(1), F(7)):
    value = max(a + lam * b for a, b in zip(intercepts, slopes))
    next_value = max(a + (lam + 1) * b for a, b in zip(intercepts, slopes))
    assert next_value - value == -3
print('Theorem 5.7 (p. 7); Assumptions 5.1 and 5.2; (8), (10)')
print('discount 1/2; agent 1: 3 actions, reward 1, cost 2, threshold 1')
print('agent 2: 2 actions, reward 1, cost 0, threshold 1')
print('discounted cost 4; excess 3; surrogate 2-3 lambda_1')
print('increase lambda_1 by 1: change -3; Phi = empty; Psi = empty')

# 2. The game of Appendix G. In s1 agent i advances with probability x_i. If both advance, the game moves to the
# absorbing state s2 with an uncertain probability p between 0.6 and 0.95; otherwise it stays in s1.
# Per step in s1, agent 1 earns 3.85 if it advances and 1 if not. Agent 2 earns 2 and pays cost 1 if it advances,
# and has reward and cost 0 if not. Its threshold is 3/2.
g, low, high, threshold = F(9, 10), F('0.6'), F('0.95'), F(3, 2)


def steps(x1, x2, p):
    """Expected discounted number of steps in s1."""
    return 1 / (1 - g * (1 - x1 * x2 * p))


def cost(x1, x2, p):
    """Discounted cost of agent 2 under kernel p."""
    return x2 * steps(x1, x2, p)


def surrogate(x1, x2, lam):
    """(8) for agent 2. The value is monotone in p, so the minimum over p is at an end point."""
    return min((2 - lam) * cost(x1, x2, p) for p in (low, high)) + lam * threshold


def reward1(x1, x2):
    """Worst-case reward of agent 1."""
    return min((1 + (F('3.85') - 1) * x1) * steps(x1, x2, p) for p in (low, high))


grid = [F(k, 20) for k in range(21)]
for x1, x2 in product(grid, grid):
    assert cost(x1, x2, high) <= cost(x1, x2, low)
    assert cost(x1, 0, low) == 0 < threshold                       # Slater's condition for agent 2
    for lam in (F(k, 4) for k in range(17)):
        p = high if lam <= 2 else low
        assert surrogate(x1, x2, lam) == 3 + (2 - lam) * (cost(x1, x2, p) - threshold)
# A minimizer over lambda_2 >= 0 needs cost(x1, x2, low) <= 3/2: for lambda_2 >= 2 the slope is 3/2 - cost(x1, x2, low).
derived = cost(F(220, 513), F(1, 3), low)
assert derived == F(190, 101) > threshold and surrogate(F(220, 513), F(1, 3), 3) < surrogate(F(220, 513), F(1, 3), 2) == 3
# Case 1: cost(x1, x2, high) < 3/2. The value increases on [0, 2], so lambda_2 = 0 and agent 2 maximizes
# 2 x2 / (1/10 + (9/10)(0.95) x1 x2), which is strictly increasing in x2. Hence x2 = 1, and the cost at p = 0.6 is
# 1 / (1/10 + (27/50) x1), smallest at x1 = 1.
assert all(cost(x1, a, high) < cost(x1, b, high) for x1 in grid for a, b in zip(grid, grid[1:]))
least = cost(1, 1, low)
assert least == F(25, 16) > threshold and all(cost(x1, 1, low) == 1 / (F(1, 10) + F(27, 50) * x1) >= least for x1 in grid)
# Case 2: both costs are 3/2. Equal costs with x2 > 0 give x1 = 0, and then the cost is 10 x2.
x2 = threshold / steps(0, 1, low)
assert x2 == F(3, 20) and cost(0, x2, low) == cost(0, x2, high) == threshold
assert all((cost(a, b, low) == cost(a, b, high)) == (a * b == 0) for a, b in product(grid, grid))
stay, advance = reward1(0, x2), reward1(1, x2)
assert advance > stay
print('Appendix G (p. 30): p =', float(high), 'for lambda_2 <= 2 and p =', float(low), 'for lambda_2 >= 2; threshold', threshold)
print('cost at p = 0.6 of the profile derived there:', derived, '> 3/2')
print('agent 2 always advances: cost at p = 0.6 at least', least, '> 3/2')
print('both costs 3/2: agent 1 never advances, agent 2 with probability', x2)
print('then agent 1 gets', stay, 'without and', advance, '=', round(float(advance), 2), 'with advancing')
print('Remark 4.3 (p. 4)')
print('OK')
