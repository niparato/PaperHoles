from fractions import Fraction as F
from itertools import product

states = list(product(range(2), repeat=2))
p = dict(zip(states, map(F, ['2/5', '1/10', '1/5', '3/10'])))
q = dict(zip(states, map(F, ['7/20', '3/20', '1/4', '1/4'])))

def marginal(dist, key):
    out = {}
    for x, prob in dist.items():
        y = key(x)
        out[y] = out.get(y, F(0)) + prob
    return out

def tv(a, b):
    return sum((abs(a.get(x, 0) - b.get(x, 0)) for x in a.keys() | b.keys()), F(0)) / 2

def conditional(dist, index, value):
    den = sum((v for x, v in dist.items() if x[index] == value), F(0))
    num = sum((v for x, v in dist.items() if x[index] == value and x[0] != x[1]), F(0))
    return num / den

assert sum(p.values()) == sum(q.values()) == 1
assert all(v > 0 for v in list(p.values()) + list(q.values()))
causal = tv(p, q)
a = tv(marginal(p, lambda x: x[0]), marginal(q, lambda x: x[0]))
u0, u1 = {0: F(9, 10), 1: F(1, 10)}, {0: F(1, 10), 1: F(9, 10)}
spurious = tv(u0, u1)
assert causal == F(1, 10) and a == 0 and spurious == F(4, 5)
assert spurious > causal > a
assert set(p) == set(q)
for i in range(2):
    for value in range(2):
        c0, c1 = conditional(p, i, value), conditional(q, i, value)
        assert c0 != c1
        print('P(Y=1 |', 'AB'[i], '=', value, '):', c0, '->', c1)
# Deterministic XOR gives the same label at each supported causal state.
for x in states:
    assert (x[0] ^ x[1]) == (x[0] != x[1])
# Compare the joint shifts used in the proof to the marginal shift.
joint_a_p = marginal(p, lambda x: (x[0], x[0] ^ x[1]))
joint_a_q = marginal(q, lambda x: (x[0], x[0] ^ x[1]))
joint_c_p = marginal(p, lambda x: (x, x[0] ^ x[1]))
joint_c_q = marginal(q, lambda x: (x, x[0] ^ x[1]))
ja, jc = tv(joint_a_p, joint_a_q), tv(joint_c_p, joint_c_q)
assert ja == jc == causal and ja > a
print('states:', ','.join(''.join(map(str, x)) for x in states))
print('P_e(AB):', *p.values())
print("P_e'(AB):", *q.values())
print('P(U=1):', u0[1], '->', u1[1])
print('TV causal:', causal, 'TV A:', a, 'TV U:', spurious)
print('TV (A,Y):', ja, 'TV ((A,B),Y):', jc)
print('OK')
