from fractions import Fraction as F
from itertools import product, combinations
from math import log, sqrt, ceil
import json

GAMMA, BONUS = F(1, 2), F(1, 4)

def reward_two_steps(types, global_action, actions):
    n = len(types)
    return sum((BONUS * (a == x) + GAMMA * (a == global_action)
                for x, a in zip(types, actions)), F(0)) / n

def solve_joint(types):
    candidates = [(reward_two_steps(types, y, a), y, a)
                  for y in (0, 1) for a in product((0, 1), repeat=len(types))]
    optimum = max(q[0] for q in candidates)
    maximizers = [q for q in candidates if q[0] == optimum]
    return optimum, maximizers

def exhaustive(n):
    k = n - 1
    x = (0,) * (n // 2) + (1,) * (n // 2)
    best, _ = solve_joint(x)
    global_probs = [F(0), F(0)]
    choices = list(combinations(range(n), k))
    for inds in choices:
        _, solutions = solve_joint(tuple(x[i] for i in inds))
        assert len(solutions) == 1
        global_probs[solutions[0][1]] += F(1, len(choices))
    expected = F(0)
    for i in range(n):
        others = [j for j in range(n) if j != i]
        subsets = list(combinations(others, k - 1))
        probs = [F(0), F(0)]
        for inds in subsets:
            _, solutions = solve_joint((x[i],) + tuple(x[j] for j in inds))
            assert len(solutions) == 1
            probs[solutions[0][2][0]] += F(1, len(subsets))
        expected += (BONUS * probs[x[i]] +
                     GAMMA * sum(global_probs[y] * probs[y] for y in (0, 1))) / n
    gap = best - expected
    assert gap == GAMMA / 2 - BONUS / (2 * k)
    return {'n': n, 'k': k, 'optimal_value': str(best),
            'algorithm_value': str(expected), 'gap': str(gap)}

def large(n):
    assert n % 2 == 0
    k = n - 1
    optimal = GAMMA + BONUS / 2
    alg = BONUS * F(n // 2, k) + GAMMA / 2
    gap = optimal - alg
    log_argument = 1280 * k ** 2.5
    leading = 4 * sqrt(log(log_argument) / (n * k))
    r42 = leading + 1 / (10 * sqrt(k))
    r44 = leading + 4 / sqrt(k)
    assert float(gap) > r42
    assert float(gap) > r44
    return {'n': n, 'k': k, 'optimal_value': str(optimal),
            'algorithm_value': str(alg), 'gap': str(gap),
            'theorem_4_2_rhs': r42, 'theorem_4_4_rhs': r44,
            'minimum_T': ceil(4 * log(2 * sqrt(k)))}

def rigorous_625_bounds():
    # ln(12,500,000,000) < 36 ln 2 < 36; sqrt(1/(625*626)) < 1/625.
    assert 12_500_000_000 < 2 ** 36
    gap = F(1249, 5000)
    r42_upper = F(24, 625) + F(1, 250)
    r44_upper = F(24, 625) + F(4, 25)
    assert gap > r42_upper and gap > r44_upper
    return {'gap': str(gap), 'theorem_4_2_strict_upper': str(r42_upper),
            'theorem_4_4_strict_upper': str(r44_upper)}

if __name__ == '__main__':
    print(json.dumps({'small_exhaustive': [exhaustive(n) for n in (4, 6, 8)],
                      'large_closed_form': [large(n) for n in (626, 100002)],
                      'rational_certificate': rigorous_625_bounds()}, indent=2))
