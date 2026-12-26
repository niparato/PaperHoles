from fractions import Fraction as F
from math import log2

p = [F(96, 100), F(48, 100), F(52, 100), F(4, 100)]
beta = F(1, 2)

def partitions(n):
    if n == 0:
        yield ()
        return
    for blocks in partitions(n - 1):
        yield blocks + ((n - 1,),)
        for j in range(len(blocks)):
            yield blocks[:j] + (blocks[j] + (n - 1,),) + blocks[j + 1:]

def entropy(probs):
    return -sum(float(q) * log2(float(q)) for q in probs if q)

def evaluate(blocks):
    weights = [F(len(b), 4) for b in blocks]
    posteriors = [sum(p[i] for i in b) / len(b) for b in blocks]
    hz = entropy(weights)
    hy_z = sum(float(w) * entropy([q, 1-q]) for w, q in zip(weights, posteriors))
    hy = entropy([sum(p)/4, 1-sum(p)/4])
    iy = hy - hy_z
    conditional = hz - iy
    confidence = sum(w * max(q, 1-q) for w, q in zip(weights, posteriors))
    return iy, iy - float(beta)*hz, conditional, hy_z, confidence

assert sum(p)/4 == F(1, 2)
assert 0 < beta < 1 and all(0 < q < 1 for q in p)
parts = list(partitions(4))
assert len(parts) == len(set(parts)) == 15
rows = [(blocks, evaluate(blocks)) for blocks in parts]
constant = next(row for row in rows if len(row[0]) == 1)
full = next(row for row in rows if len(row[0]) == 4)
other = [row for row in rows if len(row[0]) > 1]
assert constant[1][0] == 0
assert abs(constant[1][1]) < 1e-12 and abs(constant[1][2]) < 1e-12
assert max(row[1][1] for row in other) < -0.1645
assert all(row[1][2] >= -1e-12 for row in rows)
assert all(row[1][0] <= full[1][0] + 1e-12 for row in rows)
assert full[1][4] == F(37, 50) and constant[1][4] == F(1, 2)
assert constant[1][4] < full[1][4]
assert constant[1][3] > full[1][3] and constant[1][2] < full[1][2]
print('Theorem 5.2, proof p. 14')
print('p =', ', '.join(f'{float(q):.2f}' for q in p))
print('15 partitions; 14 nonconstant; beta = 1/2')
print('nonconstant maximum = about %.6f bits' % max(row[1][1] for row in other))
print('confidence: 37/50 = %.2f; 1/2 = %.2f; difference = %.2f' % (full[1][4], constant[1][4], full[1][4]-constant[1][4]))
print('H(Z|Y): full = about %.6f, constant = %.6f bits' % (full[1][2], constant[1][2]))
print('H(Y|Z): full = about %.6f, constant = %.6f bits' % (full[1][3], constant[1][3]))
print('OK')
