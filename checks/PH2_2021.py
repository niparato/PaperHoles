from fractions import Fraction as F

P = [[F(0), F(1), F(0)], [F(1,2), F(0), F(1,2)], [F(1,2), F(1,2), F(0)]]
pi = [F(1,3), F(4,9), F(2,9)]
assert all(sum(row) == 1 for row in P)
assert [sum(pi[i]*P[i][j] for i in range(3)) for j in range(3)] == pi
# Enumerate decisions: difference, (value, duration), probability.
trans = [[F(0) for _ in range(3)] for _ in range(3)]
reward = duration = win = won_length = F(0)
for d in range(3):
    for v, k in [(F(1,2), 1), (F(1), 2)]:
        w = k < d + 1  # ties go to the opponent
        dest = d-k if w else d+1
        trans[d][dest] += F(1,2)
        p = pi[d]/2
        reward += p*v*k*w
        duration += p*(k if w else 1)
        win += p*w
        won_length += p*k*w
assert trans == P
assert (reward, duration, reward/duration) == (F(7,18), F(10,9), F(7,20))
# For request probabilities a,b, (a/4+b)/(1+b/2) is increasing in both.
assert F(1)-F(1,4)/2 > 0
ideal = (F(1,4)+1)/(1+F(1,2))
bound = F(1,2)*ideal
assert ideal == F(5,6) and bound == F(5,12)
assert bound-reward/duration == F(1,15)
assert reward/win == F(7,8) and won_length/win == F(5,4)
assert (F(1,2)*1 + F(1)*2)/2 == F(5,4)
assert F(3,2) != won_length/win
assert F(5,4) != reward/win
# Repaired index (allocation+1)/share: whatever the duration, the agent wins iff the difference is at least 1.
pi_r = {-1: F(1,5), 0: F(2,5), 1: F(2,5)}
flow = {d: F(0) for d in pi_r}
reward_r = duration_r = F(0)
for d in pi_r:
    for v, k in [(F(1,2), 1), (F(1), 2)]:
        w = d >= 1  # ties go to the opponent
        p = pi_r[d]/2
        flow[d-k if w else d+1] += p
        reward_r += p*v*k*w
        duration_r += p*(k if w else 1)
assert flow == pi_r
assert reward_r/duration_r == bound
print('P =', '; '.join(' '.join(map(str, row)) for row in P))
print('pi =', ', '.join(map(str, pi)))
for name, value in [('reward', reward), ('duration', duration), ('rate', reward/duration), ('ideal', ideal), ('bound', bound), ('gap', bound-reward/duration), ('VK given win', reward/win), ('VK given request', F(5,4)), ('K given win', won_length/win), ('K given request', F(3,2)), ('rate with the repaired index', reward_r/duration_r)]:
    print(name, value)
print('OK')
