from fractions import Fraction as Q
from itertools import product
from math import log, prod

K, beta, d = 2, 0, 1
lo, p, hi = Q(1, 8), Q(1, 4), Q(3, 8)
sigma = 1 / log(3)
L, H = (0, 0), (1, 1)
prob = {H: p, L: 1-p}
deriv = {H: 1, L: -1}
assert sigma > 0 and K >= 2 and beta == 0
assert 0 < lo < p < hi < 1 and sum(prob.values()) == 1
assert max(1/lo, 1/(1-hi)) <= 8
assert all(x > y for x, y in zip(H, L))

# Gumbel difference: exp((y-x)/sigma) = 3**(y-x).
def win(x, y):
    return 1 / (1 + Q(3)**(y-x))

pairs = list(product(prob, repeat=K))
dom = {(x, y): prod(win(a, b) for a, b in zip(x, y)) for x, y in pairs}
assert win(1, 0) == Q(3, 4)
assert dom[H, L] == Q(9, 16) and dom[L, H] == Q(1, 16)
assert dom[H, H] == dom[L, L] == Q(1, 4)
print('Definition 3.2: single coordinate', win(1, 0), 'dominance', *dom.values())

D = W = gradient = mass = 0
means = {}
for x, y in pairs:
    weight = prob[x]*prob[y]
    mass += weight
    D += weight*dom[x, y]
    ranks = (1 + dom[y, x], 1 + dom[x, y])
    advantages = [1 - r/K for r in ranks]
    assert all(1 <= r <= K for r in ranks)
    assert all(0 <= a <= 1 for a in advantages)
    if x == H and y == L:
        gap = ranks[1] - ranks[0]
        assert gap == Q(1, 2) and advantages[0] > advantages[1]
        print('Assumption 3.3: rank gap', gap)
    F = means[x, y] = sum(advantages)/K
    W += weight*F
    gradient += weight*F*(deriv[x]/prob[x] + deriv[y]/prob[y])
assert mass == 1 and W == 1 - (1+D)/K
assert means[H, H] == means[L, L] and means[H, L] == means[L, H] < means[H, H]
coef = dom[H, L] + dom[L, H] - 2*dom[L, L]
assert dom[H, L] + dom[L, H] == Q(5, 8)
assert 2*(1-2*p) > 0  # derivative of the mixed-batch probability
assert coef == Q(1, 8) and D == Q(1, 4) + coef*p*(1-p)
assert gradient == -coef*(1-2*p)/K
slopes = [sum(deriv[x]*x[m] for x in prob)*d for m in range(2)]
assert slopes == [1, 1] and gradient*d == -Q(1, 32) < 0
print('D coefficient', coef, 'D', D, 'W', W, 'batch means', *means.values())
print('Lemma 3.4: return slopes', slopes, 'Eq. (15), p. 15:', gradient*d)
assert sum(slopes)/2 == 1
print('OK')
