from fractions import Fraction as Q
from math import ceil


def check(r):
    k = 2*r + 1
    M = k*k
    a2 = Q(2*(k+1), k*k)
    b = Q(1, k)
    # At z = exp(i theta), these are 2 cos(m theta), 2i sin(m theta).
    rows = []
    for m in range(1, r+1):
        rows.extend([{m: 1, -m: 1}, {m: 1, -m: -1}])
    rows.append({0: 1})
    scales_squared = [a2/4, -a2/4]*r + [b*b]
    assert len(rows) == k <= M and 2*r < M

    # Check the column norm as a Laurent polynomial, and each row
    # inner product by summing z^d over all M-th roots of unity.
    norm = {}
    diag = []
    for i, u in enumerate(rows):
        for j, v in enumerate(rows):
            total = 0
            for p, x in u.items():
                for q, y in v.items():
                    d = p+q
                    if d % M == 0:
                        total += M*x*y
                    if i == j:
                        norm[d] = norm.get(d, 0) + scales_squared[i]*x*y
            if i == j:
                diag.append(total*scales_squared[i])
            else:
                assert total == 0
    assert norm[0] == 1 and not any(norm[d] for d in norm if d)
    assert diag == [k+1]*(k-1) + [1] and min(diag) > 0
    small, large = min(diag), max(diag)
    avg = Q(M, k)
    assert large <= 2*avg and small/avg == Q(1,k)
    assert sum(diag) == M and k*small == k and ceil(small) == 1
    # For one column the column Gram is [norm[0]]; the row Gram
    # has just that one nonzero eigenvalue.
    singleton = [norm[0]] + [0]*(k-1)
    assert max(singleton) == 1 and min(singleton) == 0
    stable = sum(diag)/large
    c_tilde = large/avg
    assert stable == Q(k*k,k+1) and stable >= k/(2*c_tilde)
    assert stable > k-1

    # Both Rayleigh bounds depend only on s, not on the selected indices.
    for s in range(1, M+1):
        last = s*b*b
        other_mean = (s*norm[0]-last)/(k-1)
        assert last == Q(s,k*k) and other_mean == Q(s*(k+1),k*k)
        lower = other_mean/last
        assert lower == k+1 and lower > 3
    assert large/small == lower
    print(f'k={k}, M={M}, stable rank={stable}, minimum condition number={lower} > 3')


print('Theorem 3 and Theorem 4 (p. 6); Algorithm 3 (p. 19), Appendix I (p. 22)')
for r in (1, 2, 4, 10, 25):
    check(r)
print('OK')
