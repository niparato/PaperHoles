from fractions import Fraction as F
from math import ceil, isqrt

K, M, alpha, m = 2, 1, 1, 30
T = m**2
P = ((F(2, 3), F(1, 3)), (F(1, 3), F(2, 3)))
pi = (F(1, 2), F(1, 2))
rewards = ((0, 0), (F(1, 2), 1))
states = range(2)
assert len(rewards) == K and all(0 <= r <= 1 for row in rewards for r in row)
assert sum(pi) == 1 and all(min(row) > 0 and sum(row) == 1 for row in P)


def advance(v):
    return tuple(sum(v[i]*P[i][j] for i in states) for j in states)


def mean(v, arm):
    return sum(v[i]*rewards[arm-1][i] for i in states)


assert advance(pi) == pi and mean(pi, 1) == 0 and mean(pi, 2) == F(3, 4)
print('Theorem 4.1 (p. 6), after (41d) (p. 15)')
print('m, T:', m, T)
u = ceil((alpha - F(K, 4*alpha))**2)
forced = {}
starts = []
for t in range(1, T+1):
    if u <= t < u+K:
        forced[t] = t-u+1
        if u == t:
            starts.append(u)
    elif t == u+K:
        root = isqrt(u)
        assert root**2 == u
        u = ceil(u + F(K, alpha)*root + F(K**2, 4*alpha**2))
assert starts == [j*j for j in range(1, m+1)]
assert len(forced) == 2*m-1 and list(forced.values()).count(2) == m-1
print('forced, forced arm 2:', len(forced), m-1)


def evaluate(schedule):
    calls = [t for t in range(1, T+1) if t not in schedule]
    a, b = calls[:2]
    # Joint mass of agreement and the second state of arm 2.
    joint = [F(0), F(0)]
    for i in states:
        v = [0, 0]
        v[i] = pi[i]
        for _ in range(b-a):
            v = advance(v)
        for j in states:
            if rewards[1][i] == rewards[1][j]:
                joint[j] += v[j]
    p = sum(joint)
    assert p == (1 + F(1, 3)**(b-a))/2
    conditional = tuple(x/p for x in joint)
    assert conditional == pi == advance(conditional)
    later = p*mean(conditional, 2) + (1-p)*mean(pi, 1)
    total = sum(mean(pi, k) for k in schedule.values()) + 2*mean(pi, 2) + (len(calls)-2)*later
    print('first calls, agreement, later calls, reward per later call, total:', a, b, p, len(calls)-2, later, total)
    return (a, b), later, total


first, x, oracle = evaluate({})
other, y, wrapper = evaluate(forced)
assert first == (1, 2) and other == (3, 6) and x-y == F(1, 9)
assert T-len(forced)-2 == 839
excess = oracle-wrapper
# One segment, detector always silent: no delay, miss or false alarm.
bound = 2*alpha*isqrt(M*T)
assert isqrt(M*T)**2 == M*T
assert excess == F(3635, 36) and excess > bound
print('excess, bound, violation:', excess, bound, excess-bound)
print('OK')
