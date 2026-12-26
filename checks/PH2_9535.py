from fractions import Fraction as F
from math import isqrt, log, sqrt


def check(N):
    N0, H, M = N**2, 2, N**2 + N
    ell = 1
    while ell**3 < N:
        ell += 1
    assert (ell-1)**3 < N <= ell**3 and N0 > N
    d = M + ell
    b, g, j = 1, 2, 1  # any hidden label by action permutation
    assert 1 <= b < g <= d and 1 <= j < M
    reward = {g: 1}  # zero otherwise, start at b
    assert reward.get(b, 0) == 0 and all(0 <= v <= 1 for v in reward.values())

    L = F(1, 3*d)  # each entry
    # Constant nonzero matrix: one distinct nonzero row, singular value d*L.
    r, mu, CS = 1, 2, 1
    uv_sq = F(1, d)
    assert d*uv_sq == 1 and d*L*uv_sq == L > 0
    assert mu > 1 and uv_sq <= F(mu*r, d)
    S0 = {(i, b): F(1, 3) for i in range(M+1, d+1)}
    D = {(j, g): F(1, 3), (j, b): -F(1, 3)}
    assert S0.keys().isdisjoint(D)
    S1 = S0 | D
    assert all(S1.values()) and all(1 <= i <= d and 1 <= y <= d for i, y in S1)
    s0, s, e = len(S0), len(S1), len(D)
    denom = 4*CS*mu*r**3
    assert s0 == ell and s == ell+2 and e == 2 and e*10 < s
    assert s <= F(d, denom)

    # psi(y) is one-hot: sum of its outer products has one unit
    # contribution per diagonal and no off-diagonal contributions.
    Kdiag = 1**2
    Cpsi = 1
    Cp_psi = F(1, Kdiag)
    assert Kdiag == 1 and Cpsi == Cp_psi == 1
    values = {}
    max_projection_sq = 0
    for x in range(1, ell+1):  # one full period of state features
        for a in (j, M):  # all other action rows are identical in both cores
            common = M+1+(x-1) % ell
            assert a <= M < common <= d
            phi = {a: 1, common: 1}
            Cphi_sq = sum(v*v for v in phi.values())
            Cp_phi = max(map(abs, phi.values()))
            Cmix = Cp_phi*Cp_psi
            assert Cphi_sq == 2 and Cp_phi == Cmix == 1
            # A common null vector has +1 on action and -1 on shared rows.
            projection = sum(v*(1 if i <= M else -1) for i, v in phi.items())
            max_projection_sq = max(max_projection_sq, projection**2)
            for task, S in enumerate((S0, S1)):
                def prob(y):
                    return sum(v*(L + S.get((i, y), 0)) for i, v in phi.items())
                pb, pg, other = map(prob, (b, g, 3))
                assert min(pb, pg, other) > 0 and pb+pg+(d-2)*other == 1
                assert d*other == F(2, 3)
                good = task == 1 and a == j
                assert pg-other == (F(1, 3) if good else 0)
                assert pb-other == (0 if good else F(1, 3))
                values[task, a] = reward.get(b, 0) + pg*reward[g]
    assert values[0, j] == values[0, M] == values[1, M]
    gap = values[1, j] - values[1, M]
    assert gap == F(1, 3)
    # Largest possible union of queried labels on a reference trajectory.
    hit = F(min(M, H*N), M)
    lower = N*gap*(1-hit)
    assert hit == F(2, N+1) and lower >= F(N, 4)
    rows = H*(N-1)
    assert rows < d  # even the largest X has a nontrivial kernel
    # Rayleigh quotient upper bound for the minimum, nonnegative by PSD.
    rayleigh = F(rows*max_projection_sq, (N-1)*d)
    c1 = F(1, 10)
    assert rayleigh == 0 < c1

    Cbeta = 1
    complexity = r*Cphi_sq*Cp_psi**2 + s*Cmix**2
    assert complexity == s+2
    # Squared multipliers from (15), Theorems 4.6 and 3.7.
    cross = isqrt(Cphi_sq*Cp_phi**2*e)
    assert cross**2 == Cphi_sq*Cp_phi**2*e
    source_sq = (Cphi_sq+2*cross+Cp_phi**2*e)*Cpsi**2*Cbeta*H**5*F(N*N, N0)
    target_sq = (Cp_phi*Cpsi)**2*H**5*e*Cmix**2
    single_sq = Cphi_sq*Cpsi**2*Cbeta*H**5
    coeff = [isqrt(int(v)) for v in (source_sq, target_sq, single_sq)]
    assert [v*v for v in coeff] == [source_sq, target_sq, single_sq]
    assert coeff == [16, 8, 8]
    transfer = sqrt(source_sq*complexity*log(d*N0*H)) + sqrt(target_sq*N*log(d*N*H))
    single = sqrt(single_sq*complexity*N*log(d*N*H))
    assert lower > max(single, transfer)
    print('N, N0, M, ell, d:', N, N0, M, ell, d)
    print('s0, s, e, sparsity divisor:', s0, s, e, denom)
    print('gap, hit bound, regret lower bound:', gap, hit, lower)
    print('Gram minimum, example positive threshold:', rayleigh, c1)
    print('coefficients, transfer, single:', coeff, transfer, single)


print('Definition 2.1; Assumptions 3.1, 3.4, 4.1, 4.3; Theorems 4.6, 3.7; (15), (20); pp. 13, 14, 17')
for episodes in (10**9, 10**12):
    check(episodes)
print('OK')
