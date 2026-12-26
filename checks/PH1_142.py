from fractions import Fraction as F

pay = {(0, 0): F(10), (0, 1): F(0), (1, 0): F(0), (1, 1): F(9)}
actions = tuple(pay)
C = F(1, 20)
assert sum(F(1, 4) for a in actions) == 1
optimal = {a for a in actions if pay[a] == max(pay.values())}
assert optimal == {(0, 0)} and C > 0

def recognition(g):
    # Globally minimize the convex piecewise quadratic over all breakpoints.
    breaks = sorted(set(pay.values()))
    candidates = list(breaks)
    for low, high in zip([None] + breaks, breaks + [None]):
        probe = (high - 1 if low is None else low + 1 if high is None else (low + high) / 2)
        active = [g] + [a for a in actions if a != g and pay[a] > probe]
        v = sum((pay[a] for a in active), F()) / len(active)
        if (low is None or v >= low) and (high is None or v <= high):
            candidates.append(v)
    def loss(v):
        return (v-pay[g])**2 + sum((max(F(), pay[a]-v)**2 for a in actions if a != g), F())
    v = min(candidates, key=loss)
    values = {a: v if a == g else min(v, pay[a]) for a in actions}
    chosen = {a for a in actions if values[a] >= v-C}
    assert g in chosen and v == F(19, 3)
    return v, values, chosen

def fit(chosen):
    # Three observed entries determine an additive 2x2 matrix.
    missing, = set(actions) - chosen
    matrix = dict(pay)
    matrix[missing] = pay[(1-missing[0], missing[1])] + pay[(missing[0], 1-missing[1])] - pay[(1-missing[0], 1-missing[1])]
    assert matrix[(0, 0)] + matrix[(1, 1)] == matrix[(0, 1)] + matrix[(1, 0)]
    assert sum((matrix[a]-pay[a])**2 for a in chosen) == 0
    q1 = (matrix[(0, 0)], matrix[(1, 0)])
    q2 = (F(0), matrix[(0, 1)]-matrix[(0, 0)])
    assert all(matrix[a] == q1[a[0]] + q2[a[1]] for a in actions)
    greedy = max(actions, key=matrix.get)
    assert sum(matrix[a] == matrix[greedy] for a in actions) == 1
    assert greedy == (max(range(2), key=q1.__getitem__), max(range(2), key=q2.__getitem__))
    return matrix, greedy

def show(matrix):
    return [[str(matrix[(i, j)]) for j in range(2)] for i in range(2)]

g = (0, 1)
assert max(range(2), key=(1, 0).__getitem__) == g[0]
assert max(range(2), key=(0, 1).__getitem__) == g[1]
states = []
for _ in range(2):
    v, qr, chosen = recognition(g)
    # For each non-greedy action, a positive individual advantage gap permits
    # nonnegative recognition coefficients producing exactly v - qr[a].
    assert all(v >= qr[a] for a in actions)
    matrix, next_g = fit(chosen)
    states.append((g, chosen, matrix, next_g))
    print('V =', v, 'C =', C, 'Qr =', show(qr), 'Ar =', sorted(chosen))
    print('Qtot =', show(matrix), 'greedy =', next_g)
    g = next_g
assert g == states[0][0] and states[0][3] == states[1][0]
assert all(s[0] not in optimal and s[1] != optimal for s in states)
# Step of the proof: losses summed over the recognition set of the first update.
old, _, fitted, new = states[0]
m, _, current_set = recognition(old)
proposed = {a: pay[(0, 0)] if a == (0, 0) else m for a in actions}
proposed_loss = sum((proposed[a]-pay[a])**2 for a in current_set)
# A critic with its maximum at old and value t there has loss at least
# f(t) = (t-pay[old])^2 + sum over the other recognized a of max(pay[a]-t, 0)^2.
# f is convex and f'(m) = 0, so f(m) is the least loss; the constant m attains it.
others = [a for a in current_set if a != old]
assert m-pay[old] == sum(max(F(), pay[a]-m) for a in others)
kept_loss = (m-pay[old])**2 + sum(max(F(), pay[a]-m)**2 for a in others)
assert kept_loss == sum((m-pay[a])**2 for a in current_set)
assert proposed_loss == F(425, 9) and kept_loss == F(546, 9) and proposed_loss < kept_loss
# The fitted critic has loss zero and a new greedy action, which is not optimal either.
fitted_loss = sum((fitted[a]-pay[a])**2 for a in current_set)
assert fitted_loss == 0 and new != old and new not in optimal and pay[new] == pay[old] == 0
assert proposed[(0, 0)] + proposed[(1, 1)] != proposed[(0, 1)] + proposed[(1, 0)]
print('critic of the proof: loss', proposed_loss)
print('critics with maximum at', old, ': loss at least', f'{kept_loss*9}/9')
print('fitted critic: loss', fitted_loss, 'greedy =', new, 'payoff =', pay[new])
print('OK')
