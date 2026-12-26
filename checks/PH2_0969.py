import math
from fractions import Fraction

# The finite instance is one member of the asymptotic family in the text.
T = 10**6
delta = Fraction(1, 10)
H, arms, bad = 1, 7, 6
cover = 1 + bad * T
beta = math.log(T*T*cover / float(delta))
eta = math.sqrt(bad * math.log(T) * math.log(arms) / T)
n = math.floor(beta) + 1

# Every function differs from r on at most one bad action.  Its loss at
# counts n_j is n_j theta^2; r has zero loss and every backup is r.
r = [Fraction(1)] + [Fraction(0)] * bad
assert max(r) == H and min(r) == 0
assert all(r[j] == 0 for j in range(1, arms))
for j in range(1, arms):
    f = r.copy()
    f[j] += 1
    assert all(0 <= x <= H for x in f)
    assert sum(x != y for x, y in zip(f, r)) == 1
# A Dirac-independent sequence cannot repeat a support point.
supports = [{j} for j in range(1, arms)]
assert len(set.union(*supports)) == bad
assert all(len(s) == 1 for s in supports)
# Grid spacing 1/T covers each interval, with the origin shared.
assert cover == 1 + sum(T for _ in supports)

# At a refresh with equal counts n, the maximizers are distinct functions.
value = math.sqrt(beta / n)
assert n > beta and value < 1
individual_losses = [n * value**2 for _ in supports]
envelope_loss = sum(individual_losses)
threshold = 5 * H**2 * beta
assert all(abs(loss-beta) < 1e-10 for loss in individual_losses)
assert envelope_loss > threshold
# A subsequent action 0 adds no loss; the minimizer remains r. This is the
# actual left side of (58), while its claimed lower bound is 3 H^2 beta.
action0_extra = (r[0] - r[0])**2
increase = float(action0_extra)
assert increase < 3 * H**2 * beta
# The envelope has multiple nonzero deviations, unlike any member of F.
assert sum(value > 0 for _ in supports) > max(map(len, supports))

# SEC: for each arm x_t is its occupancy and theta in [0,1].
# theta^2*x_t^2/max(1,theta^2*sum_previous x) <=
# x_t/max(1,sum_previous x), and summing by arms is harmonic.
assert Fraction(6, 7) == 1 - Fraction(1, arms)
print('T =', T, 'delta =', delta, 'cover =', cover)
print('beta =', beta, 'eta =', eta, 'n =', n)
print('envelope loss =', envelope_loss, 'threshold =', threshold)
print('equation (58): increase =', increase, 'claimed lower bound =', 3*beta)
print('SEC <=', bad * (1 + math.log(T)), 'dimension <=', bad)
print('limiting regret fraction =', Fraction(6, 7))
print('OK')
