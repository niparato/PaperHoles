from fractions import Fraction as F


def mean(v):
    return sum(v) / len(v)


def uniform(n):
    Q = [[F(1, n)] * n for _ in range(n)]
    assert all(sum(row) == 1 and min(row) >= 0 for row in Q)
    assert Q == list(map(list, zip(*Q)))
    # The constant vector and the differences e_i - e_0 form a basis.
    assert mix(Q, [1] * n) == [1] * n
    spectrum = [1]
    for i in range(1, n):
        v = [-1] + [0] * (n - 1)
        v[i] = 1
        w = mix(Q, v)
        assert w == [w[i] * z for z in v]
        spectrum.append(w[i])
    rho = max(map(abs, spectrum[1:])) ** 2
    assert rho == 0 < 1
    print('Assumption 3.1:', n, spectrum, 'rho', rho)
    return Q


def mix(Q, x):
    return [sum(q * z for q, z in zip(row, x, strict=True)) for row in Q]


a = list(map(F, (0, 0, 1)))
N, c, K, gamma = len(a), 3, 1, F(1, 2)
Q, R = uniform(N), uniform(N - 1)
# Singleton datasets with distinct client tags; loss ignores the tag.
data = [[(i, z)] for i, z in enumerate(a, 1)]
kept = [s for s in data if s[0][0] != c]
assert len({s[0][0] for s in data}) == N and all(len(s) == 1 for s in data)


def loss(x, sample):
    return (x - sample[1]) ** 2 / 2


def grad(x, sample):
    # Exact central difference for a quadratic.
    return (loss(x + 1, sample) - loss(x - 1, sample)) / 2


def local(v, sets):
    for _ in range(K):
        v = [x - gamma * grad(x, s[0]) for x, s in zip(v, sets, strict=True)]
    return v


curvature = []
for sets in (data, kept):
    center = mean([s[0][1] for s in sets])
    assert mean([grad(center, s[0]) for s in sets]) == 0
    A2, B2 = F(8, 9), 2
    for s in sets:
        sample = s[0]
        b = grad(0, sample)
        h = grad(1, sample) - b
        curvature.append(h)
        assert h == 1 and b == -sample[1]
        # Both coefficients of the affine gradient noise vanish.
        for x in (0, 1):
            noise = grad(x, sample) - mean([grad(x, z) for z in s])
            assert noise ** 2 / 1 <= 1 and noise == 0
        # Slack in 4.2 as a polynomial in u = x - center.
        d = grad(center, sample)
        assert B2 > 1 and A2 - d*d - d*d/(B2 - 1) >= 0
    print('Assumptions 4.1, 4.2: center', center, 'A^2', A2, 'B^2', B2)
L, lam = max(map(abs, curvature)), min(curvature)
assert L == lam == 1 and 0 < gamma <= F(2, L + lam)
G = 1 - gamma * L * lam / (L + lam)
assert G == F(3, 4)
print('Assumption 3.2: L, lambda, G', L, lam, G)
zero = [F(0)] * N
one = [F(1)] * N
offset = mean(local(zero, data))
slope = mean(local(one, data)) - offset
assert slope == F(1, 2) and offset == F(1, 6)
assert abs(slope) < 1 and offset / (1 - slope) == mean(a) == F(1, 3)
assert local(zero[:-1], kept) == zero[:-1]
assert all(abs(y - x) <= G**K for x, y in zip(local(zero[:-1], kept), local(one[:-1], kept)))
x, w = zero, zero[:-1]
assert len(set(x + w)) == 1 and K >= 1
omega, D = [], []


def removal(R, y, x, c):
    # D_c^p of the repair: y before mixing, x after mixing, c counted from 1.
    rest, own = y[:c-1] + y[c:], x[:c-1] + x[c:]
    return mean([abs(m - v) for m, v in zip(mix(R, rest), own, strict=True)])


print('Theorem 4.4')
for t in range(1, 11):
    omega.append(abs(x[c-1] - mean(x)) / (N-1))
    y, z = local(x, data), local(w, kept)
    x, w = mix(Q, y), mix(R, z)
    assert len(set(x)) == 1 and w == zero[:-1]
    if t == 1:
        assert y == [0, 0, F(1, 2)] and z == [0, 0]
        rhs44 = max(abs(z[j] - y[j]) for j in range(len(z)))
        for i in range(len(w)):
            lhs44 = abs(w[i] - x[i])
            assert lhs44 == F(1, 6) > rhs44 == 0
            print('p. 17 (44):', lhs44, '>', rhs44)
    S = abs(mean(w) - mean(x))
    bound = sum(G**((t-p-1)*K) * v for p, v in enumerate(omega))
    assert S == (1 - F(1, 2)**t)/3 and S > bound == 0
    D.append(removal(R, y, x, c))
    assert D[-1] == abs(y[c-1] - mean(x))/(N-1) == F(1, 6)
    repaired = abs(x[c-1] - mean(x))/(N-1)
    repaired += sum(G**((t-p-1)*K) * v for p, v in enumerate(D))
    assert S <= repaired
    if t == 1:
        print('Theorem 4.5, t = 1: noise scale is a constant times', bound, 'as printed,', repaired, 'as repaired')
    print(t, 'S', S, 'bound', bound, 'repaired bound', repaired)

# Repair with changing sparse graphs and quadratics h x^2/2 - b x, also non-convex.
h, b = [F(-1), F(1), F(1, 2), F(-1, 2)], [F(2), F(-1), F(3), F(1)]
N, K, L = 4, 2, 1
G = 1 + gamma * L
# Two rings; without any one client each of them is still a connected path.
rings = [[(0, 1), (1, 2), (2, 3), (3, 0)], [(0, 2), (2, 1), (1, 3), (3, 0)]]


def weights(edges):
    Q = [[F(0)] * N for _ in range(N)]
    for i, j in edges:
        Q[i][j] = Q[j][i] = F(1, 3)
    for i in range(N):
        Q[i][i] = 1 - sum(Q[i])
    return Q


def steps(v, who):
    for _ in range(K):
        v = [x - gamma * (h[i] * x - b[i]) for x, i in zip(v, who, strict=True)]
    return v


everyone = list(range(N))
gap = [abs(p - q) for p, q in zip(steps([F(1)] * N, everyone), steps([F(0)] * N, everyone))]
assert max(gap) <= G**K
print('(43): largest Lipschitz constant of the', K, 'local steps', max(gap), '<= G^K =', G**K)
for c in range(1, N + 1):
    keep = [i for i in everyone if i != c - 1]
    x, w, D = [F(0)] * N, [F(0)] * (N - 1), []
    for t in range(1, 7):
        Q = weights(rings[t % 2])
        # Each retained client adds the weight of client c to its own.
        R = [[Q[i][j] + (Q[i][c-1] if i == j else 0) for j in keep] for i in keep]
        assert all(sum(row) == 1 for row in Q + R) and R == list(map(list, zip(*R)))
        y, z = steps(x, everyone), steps(w, keep)
        x, w = mix(Q, y), mix(R, z)
        D.append(removal(R, y, x, c))
        assert D[-1] == sum(Q[i][c-1] * abs(y[i] - y[c-1]) for i in keep) / (N-1)
        S = abs(mean(w) - mean(x))
        repaired = abs(x[c-1] - mean(x))/(N-1)
        repaired += sum(G**((t-p-1)*K) * v for p, v in enumerate(D))
        assert S <= repaired
    print('changing graphs, client', c, 'round', t, 'S', round(float(S), 3), 'repaired bound', round(float(repaired), 3))
print('OK')
