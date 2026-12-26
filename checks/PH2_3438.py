from fractions import Fraction as F
from math import exp, log
from random import Random


def check(M, e):
    assert M >= 2 and 0 < e <= 1
    c = (16*M**2, 1)
    a, b = e/(16*M), e
    A = (1/a, 1/b)
    assert min(A) > 0 and min(c) > 0
    zero = (0, 0)
    initial = (zero, zero, (e, e))
    advice = ((a, 0), (0, b), initial[-1])
    aux = (*advice[:2], (0, b))
    K = len(advice)

    def dot(x, y):
        return sum(u*v for u, v in zip(x, y, strict=True))

    for old, s, h in zip(initial, advice, aux):
        assert all(0 <= u <= v <= 1 and 0 <= w <= v for u, v, w in zip(old, s, h))
        assert dot(A, s) >= 1 and dot(A, h) == 1
    assert dot(A, initial[-1]) > 1
    totals = [tuple(map(sum, zip(*S))) for S in (initial, advice)]

    def rho(times):
        return max(x/y for col in zip(*times) for x in col for y in col if y > 0)

    r = rho(totals)
    assert r == 2 and rho(totals[1:]) == 1 and K*r == 6
    d, delta = [tuple(v/K for v in pair) for pair in totals]
    assert d == (e/3, e/3) and delta == ((e+a)/3, 2*e/3)

    def allocation(S, W):
        assert all(sum(row) >= 1 for row in W)
        return tuple(dot(col, row) for col, row in zip(zip(*S), W))

    for k in range(2):
        row = tuple(int(j == k) for j in range(K))
        W = (row, row)
        assert min(row) >= 0 and sum(row) == 1
        assert dot(A, allocation(aux, W)) == 1
        assert allocation(advice, W) == advice[k]

    # D_i(u) = c_i ln R_i(u); positive at zero and strictly increasing.
    def R(i, u):
        return (u + delta[i])/d[i]

    assert all(R(i, 0) > 1 and c[i]/delta[i] > 0 for i in range(2))
    p, q = R(0, a), R(1, 0)
    assert p == 1 + F(1, 4*M) and q == 2
    # Strict bounds (z-1)/z < ln z < z-1 for z > 1.
    upper = a*c[0]*(p-1)
    lower = b*c[1]*(q-1)/q
    assert upper == e/4 < e/2 == lower
    y = advice[0] if upper < lower else None
    x = tuple(max(u, v) for u, v in zip(zero, y))
    alg = dot(c, x)
    opt = min(dot(c, s) for s in advice)
    assert opt == dot(c, advice[1]) == min(ci/ai for ci, ai in zip(c, A)) == e
    assert alg == M*e and alg/opt == M > 1

    # Equation (1): coefficients of ln p on the left, gamma coefficients on the right.
    lhs = [s[0]*c[0] for s in advice]
    gamma = [h[0]*A[0] for h in aux]
    assert gamma[1] == gamma[2] == 0 and lhs[2] > lhs[1] == 0 and p > 1
    signed = ((e/a, 0, -1), (1, 0, 0))
    coverage = dot(A, allocation(aux, signed))
    assert coverage == e/a >= 1
    assert allocation(advice, signed) == zero and dot(A, zero) < 1
    print('M', M, 'epsilon', e, 'c', c, 'a,b', a, b, 'K rho', K*r)
    print('marginal bounds', upper, lower, 'ALG', alg, 'OPT', opt, 'ratio', alg/opt)
    print('lambda_1:', lhs[1], 'vs', lhs[2], '* ln', p, 'signed coverage', coverage, 'vs 0')


def repaired(c, rows, advice, aux):
    """Program with one entropy term per resource and expert, shift s/K; g prices auxiliary coverage.

    In these instances every resource has an expert with zero advice, so no weight sum binds.
    """
    n, K = len(c), len(advice[0])
    y, total = [[0.0]*n for _ in range(K)], 0.0
    for A, S, H in zip(rows, advice, aux):
        pairs = [(k, i) for k in range(K) for i in range(n) if S[k][i] > 0]

        def step(g):
            z = [row[:] for row in y]
            for k, i in pairs:
                u = S[k][i]/K
                z[k][i] = (y[k][i] + u)*exp(A[i]*H[k][i]*g/(c[i]*S[k][i])) - u
            return z, sum(A[i]*H[k][i]*z[k][i]/S[k][i] for k, i in pairs)

        low = g = 0.0
        if step(g)[1] < 1:
            g = 1e-9*min(c)
            while step(g)[1] < 1:
                low, g = g, 2*g
            for _ in range(60):
                mid = (low + g)/2
                low, g = (mid, g) if step(mid)[1] < 1 else (low, mid)
        z = step(g)[0]
        tiny = 1e-9*(g + sum(c[i]*S[k][i] for k, i in pairs))
        assert sum(A[i]*z[k][i] for k, i in pairs) >= 1 - 1e-9
        assert sum(c[i]*(z[k][i] - y[k][i]) for k, i in pairs) <= 2*g + tiny
        for k in range(K):
            logs = [(i, log((z[k][i] + S[k][i]/K)/(y[k][i] + S[k][i]/K))) for i in range(n) if S[k][i] > 0]
            assert abs(sum(c[i]*S[k][i]*v for i, v in logs) - g) <= tiny
        total += g
        y = z
    alg = sum(c[i]*y[k][i] for k in range(K) for i in range(n))
    best = min(sum(c[i]*s[i] for i in range(n)) for s in advice[-1])
    assert total <= best*log(1 + K*alg/best)*(1 + 1e-6) and alg <= (4*log(K + 1) + 2)*best
    return alg/best


def random_instance(rng):
    """Eight rows, three resources, three experts; expert k avoids resource k and is sometimes wasteful."""
    c = [rng.uniform(.1, 10) for _ in range(3)]
    S, rows, advice, aux = [[0.0]*3 for _ in range(3)], [], [], []
    for _ in range(8):
        A, H = [rng.uniform(.1, 10) for _ in range(3)], []
        for k in range(3):
            p, q = rng.sample([i for i in range(3) if i != k], 2)
            lack = 1 - A[p]*S[k][p] - A[q]*S[k][q]
            if lack > 0:
                S[k][p] += lack/A[p]*rng.choice((1, 1, 20))
            h = [0.0]*3
            h[p] = min(S[k][p], 1/A[p])
            h[q] = max(0.0, 1 - A[p]*h[p])/A[q]
            H.append(h)
        rows.append(A)
        advice.append([s[:] for s in S])
        aux.append(H)
    return c, rows, advice, aux


print('Theorem 3 p. 8; Algorithm 1 p. 7; initialization p. 25; LIN-COMB is the best expert p. 17; cost factor 16')
for m in (2, 16, 256, 65536):
    check(m, F(1, 16))
for m in (2, 256, 65536):
    e = 1/16
    a = e/(16*m)
    r = repaired((16*m**2, 1), [(1/a, 1/e)], [((a, 0), (0, e), (e, e))], [((a, 0), (0, e), (0, e))])
    print('one entropy term per expert: M', m, 'ratio', round(r, 3))
rng = Random(1)
print('worst ratio on 300 random instances', round(max(repaired(*random_instance(rng)) for _ in range(300)), 3))
print('OK')
