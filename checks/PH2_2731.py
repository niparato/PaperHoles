from fractions import Fraction as F
from itertools import product

K, p = 2, 1
H = F(1, 2)
groups = (0, 1)
labels = (1, 2)
f = {'a': (F(1, 3), F(2, 3)), 'b': (F(2, 3), F(1, 3))}
pa = (F(3, 4), F(1, 4))
channels = (((1, 0), (0, 1)), ((H, H), (0, 1)))
assert K == len(labels) and p >= 1
assert all(len(s) == K and min(s) >= 0 and sum(s) == 1 for s in f.values())
assert all(len(set(component)) == len(f) for component in zip(*f.values()))

joint = {}
for g, x, y, z in product(groups, f, labels, labels):
    px = pa[g] if x == 'a' else 1 - pa[g]
    joint[g, x, y, z] = H * px * H * channels[g][y-1][z-1]
assert min(joint.values()) >= 0 and sum(joint.values()) == 1


def P(g=None, x=None, y=None, z=None):
    return sum(w for atom, w in joint.items()
               if all(t is None or t == v for t, v in zip((g, x, y, z), atom)))


def det(M):
    (a, b), (c, d) = M
    return a*d - b*c


def forward(M, v):
    return tuple(sum(a*b for a, b in zip(col, v)) for col in zip(*M))


def recover(M, v):
    (a, b), (c, d) = M
    u, w = v
    return ((d*u-c*w)/det(M), (a*w-b*u)/det(M))


def diff(u, v):
    return tuple(a-b for a, b in zip(u, v))


def gap(v):
    return sum(abs(t)**p for t in v)/K  # p=1, so the outer root is the identity


T = tuple(tuple(P(y=i, z=j)/P(y=i) for j in labels) for i in labels)
for i, j in product(range(K), repeat=2):
    assert T[i][j] == sum(P(g)*channels[g][i][j] for g in groups)
for M in (*channels, T):
    assert all(min(row) >= 0 and sum(row) == 1 for row in M)
    assert det(M) != 0
    print('channel', *(str(t) for row in M for t in row), 'det', det(M))
assert channels[0] != T
for g, x, y, z in product(groups, f, labels, labels):
    assert P(g) == H and P(g, x) > 0
    assert P(g, x, y) == H*P(g, x)
    assert P(g, x, y, z)/P(g, x, y) == P(g, y=y, z=z)/P(g, y=y) == channels[g][y-1][z-1]

print('Theorem 4.1 (p. 5); Definition 3.2; Assumptions 3.1 and 3.2; Definition 3.4')
print('Corollary 4.1.1; Remark 4.2; p. 19: (9), (10), (12), (13)')
values = {}
for x in f:
    pi = tuple(P(x=x, y=i)/P(x=x) for i in labels)
    noisy = tuple(P(x=x, z=j)/P(x=x) for j in labels)
    weights = [P(g, x)/P(x=x) for g in groups]
    assert all(P(0, x, i)/P(x=x, y=i) == weights[0] for i in labels)
    predicted = forward(T, pi)
    pooled = recover(T, noisy)
    print(x, 'score', *f[x], 'weights', *weights, 'clean', *pi,
          '(10) actual', *noisy, 'predicted', *predicted, 'inverse', *pooled)
    assert noisy != predicted and pooled != pi
    repaired = [0, 0]
    for g, M in enumerate(channels):
        clean_g = tuple(P(g, x, i)/P(g, x) for i in labels)
        noisy_g = tuple(P(g, x, z=j)/P(g, x) for j in labels)
        assert clean_g == pi == (H, H)
        assert forward(M, clean_g) == noisy_g
        restored = recover(M, noisy_g)
        assert restored == clean_g
        for k in range(K):
            repaired[k] += weights[g]*restored[k]
        shift = recover(M, diff(noisy_g, noisy))
        mismatch = diff(recover(M, noisy), pooled)
        rhs = tuple(a+b for a, b in zip(shift, mismatch))
        assert rhs == diff(clean_g, pooled)
        values[g, x] = gap(diff(clean_g, pi)), gap(rhs)
        print('group', g, 'noisy', *noisy_g, 'vector', *rhs, 'half norm', gap(rhs))
        assert values[g, x] == (0, F(1, 12))
        blend = [0, 0]  # sum over h of P(G=h | S) (A_g - A_h) applied to the noisy posterior of h
        for h, N in enumerate(channels):
            noisy_h = tuple(P(h, x, z=j)/P(h, x) for j in labels)
            for k, t in enumerate(diff(recover(M, noisy_h), recover(N, noisy_h))):
                blend[k] += weights[h]*t
        corrected = tuple(a+b for a, b in zip(shift, blend))
        print('group', g, 'corrected vector', *corrected)
        assert corrected == diff(clean_g, pi) == (0, 0)
    assert tuple(repaired) == pi

for g in groups:
    for condition in (None, g):
        lhs, rhs = (sum(P(condition, x)/P(condition)*values[g, x][k] for x in f)
                    for k in range(2))
        print('group', g, 'condition', condition, 'lhs', lhs, 'rhs', rhs)
        assert lhs == 0 < rhs and rhs-lhs == F(1, 12)
print('OK')
