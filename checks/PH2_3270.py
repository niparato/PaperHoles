from sympy import Matrix, Rational as R, sqrt


def lewis(z):
    assert z.cols == z.rank() == 1 and all(x != 0 for x in z)
    u = z / z.norm(1)
    weights = u.applyfunc(abs)
    q = Matrix([x / sqrt(w) for x, w in zip(u, weights)])
    assert q.dot(q) == 1
    return u, weights, q


def check(n):
    assert n >= 4 and n % 2 == 0
    lam = 1
    assert lam > 0
    client = [(R(2, n), 1)] * (n // 2) + [(-R(2, n), 1)] * (n // 2)
    z = Matrix([x for x, weight in client if weight == 1])
    assert z.shape == (n, 1)
    aug = z.col_join(Matrix([lam]))
    ratios = []
    for sign in (1, -1):  # homogeneous on each half-line
        pos = sum(max(x, 0) for x in sign * z)
        neg = sum(max(-x, 0) for x in sign * z)
        assert pos == neg == 1
        ratios.append((pos + lam * max(sign, 0)) / (neg + lam * max(-sign, 0)))
    assert ratios == [2, R(1, 2)]
    u, d, b = lewis(z)
    uh, dh, Q = lewis(aug)
    assert u == z / 2 and all(w == R(1, n) for w in d)
    assert uh == aug / 3
    m = b.dot(z)
    assert m == 2 / sqrt(n) and m > 0
    sd = m**2 / (m**2 + lam)
    total = sum(dh[:n])
    assert total == R(2, 3) > sd == R(4, n + 4)
    assert total / sd == R(n + 4, 6)
    # Repaired definition: B = D1^(-1/2) Z D2^(1/2) with the weights of aug, and lam^2.
    B = Matrix([x / sqrt(w) for x, w in zip(z, dh[:n])]) * sqrt(dh[n])
    s2 = B.dot(B)
    assert s2 == 2 and s2 / (s2 + lam**2) == total
    # The scalar SVD of positive M has both singular vectors equal to 1.
    N = (b * m).col_join(Matrix([sqrt(lam)])) / sqrt(m**2 + lam)
    assert N == aug / sqrt(1 + R(4, n)) and N.dot(N) == 1
    assert Q[-1]**2 == R(1, 3) < N[-1]**2 == R(n, n + 4)
    assert sum(x**2 for x in Q[:n]) == total
    assert sum(x**2 for x in N[:n]) == sd
    if n == 4:
        assert sd == R(1, 2) and total - sd == R(1, 6)
    print(n, max(ratios), m, total, sd, total - sd, total / sd, Q[-1]**2, N[-1]**2, s2)


print('Lemma B.3 (p. 14), Lemma 5.5 (pp. 6-7), Definition 5.4, Lemma 5.2, Definition 5.1')
print('n mu M sum sd gap ratio Q_last^2 N_last^2 s_1^2')
for size in (4, 6, 100):
    check(size)
print('OK')
