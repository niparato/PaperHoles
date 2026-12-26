from fractions import Fraction as F
from math import log, sqrt

print('Theorem 3.2 (12), sections 2.1-2.3, Appendix A.3 pp. 14-15 (43)')
eps = F(1, 8)
delta = F(1, 4)
assert 0 < eps < F(1, 4) and 0 < delta < 1
loss = (0, 1)
base = (F(1, 2), F(1, 2))
assert all(0 <= t <= 1 for t in loss)
assert min(base) > 0 and sum(base) == 1
phi, norm2 = [], []
for seen in (0, 1):
    p1 = base[1] - eps * seen
    post = (1 - p1, p1)
    kernel = [(q - p) / eps for p, q in zip(base, post)]
    assert sum(kernel) == 0 and sum(post) == 1
    assert all(p > abs(d) / 4 for p, d in zip(base, kernel))
    phi.append(sum(t * (q - p) for t, q, p in zip(loss, post, base)))
    norm2.append(sum(d*d / p for d, p in zip(kernel, base)))
    assert phi[seen] == -eps * seen and norm2[seen] == 4 * seen


def mass(j):
    return F(1, j * (j + 1))


# Sum the finite prefix exactly; the remaining tail telescopes to 1/b.
for k in (0, 10, 20, 40, 80):
    n = 2**k
    b = (2*n - 1).bit_length()
    assert 2**(b-1) < 2*n <= 2**b
    for j in range(1, b + 1):
        assert mass(j) == F(1, j) - F(1, j+1) > 0
    tail = 1 - sum(map(mass, range(1, b)))
    assert tail == F(1, b)
    assert (2**b - n) * (mass(b) / 2**b) >= mass(b) / 2
    missing = tail / 2
    gap_min = missing * (phi[0] - phi[1])
    assert gap_min == eps / (2*b)
    # An actual possible sample: n distinct points in block b.
    a = n * mass(b) / 2**b
    assert 0 < a <= 1 - missing
    true = a * phi[1] + (1-a) * phi[0]
    empirical = phi[1]
    w = empirical - true
    assert w == -eps * (1-a) <= -gap_min < 0
    cost = a * norm2[1] + (1-a) * norm2[0]
    assert cost == 4*a <= 4
    var = a*(phi[1]-true)**2 + (1-a)*(phi[0]-true)**2
    assert var == eps**2*a*(1-a) <= eps**2/4
    h = log(2/delta)
    scale = eps * sqrt(max(norm2)*h/n)
    bernstein = sqrt(2*var*h/n) + 2*h/(3*n)
    print(n, b, 'minimum gap bound', gap_min, 'scale cap', scale,
          'ratio floor', gap_min/scale, 'W', w, 'Bernstein', bernstein)
    if k >= 20:
        # Uniform in the sample, using log(8) < 3 since e > 2.
        assert gap_min**2 > eps**2 * max(norm2) * 3 / n
        remainder = gap_min - F(2, n)
        assert remainder > 0 and remainder**2 > 2*(eps**2/4)*3/n
        assert -w > bernstein and -w > scale
print('OK')
