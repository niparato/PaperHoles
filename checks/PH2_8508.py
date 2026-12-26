from fractions import Fraction as F
from math import comb, erfc, sqrt
from decimal import Decimal as D, getcontext

getcontext().prec = 40
m, n, nL, k = 25, 50, 25, 50
delta = F(1, 4)
psi_h, psi_r = 0, (0,) * k
ah, atheta, ar = 1, 1, F(1, k)
assert 0 < delta < 1 and min(ah, atheta, ar) > 0
assert 20 <= nL <= n - 20 and m <= k
assert comb(n, nL) * F(1, comb(n, nL)) == 1
law = {(x, 0): F(1, k) for x in range(k)}
assert sum(law.values()) == 1 and min(law.values()) > 0


def loss(y, pred):
    return abs(y - pred)


assert all(0 <= loss(y, z) <= 1 for y in (0, 1) for z in (0, 1))

# Up to relabeling categories, every sample has one of these count profiles.
def profiles(total, cap):
    if not total:
        yield ()
    for j in range(1, min(total, cap) + 1):
        for rest in profiles(total - j, j):
            yield (j,) + rest


risks, costs = [], []
for profile in profiles(m, m):
    counts = profile + (0,) * (k - len(profile))
    assert sum(counts) == m and len(counts) == k
    h = [F(c, m) / m for c in counts]
    pred = [int(v <= 0) for v in h]
    empirical = sum(F(c, m) * loss(0, z) for c, z in zip(counts, pred))
    risk = sum(p * loss(y, pred[x]) for (x, y), p in law.items())
    assert empirical == 0 and risk == 1 - F(len(profile), k)
    risks.append(risk)
    assert sum(h) == F(1, m) and sum(v*v for v in h) <= F(1, m*m)
    # Gaussian coordinate loss at the draw versus loss at its mean.
    for v, z in zip(h, pred):
        gibbs = erfc(float(v) / sqrt(2 * atheta)) / 2
        assert (gibbs == 0.5 and z == 1) if v == 0 else (0 < gibbs < 0.5 and z == 0)
    squared = sum((v - r)**2 + ar for v, r in zip(h, psi_r))
    costs.append(squared / (2 * atheta))

lower = min(risks)
assert lower == 1 - F(m, k) == F(1, 2)
meta = F(psi_h**2, 2 * ah)
hyper = sum(r*r for r in psi_r) / (2 * ar)
assert meta == hyper == 0
kl = n * max(costs)
assert kl == F(n, 2) * (1 + F(1, m*m))


def dec(q):
    return D(q.numerator) / q.denominator


t = 3 * D(nL).ln() * (nL * (1 - D(nL)/n)).sqrt()
c1 = (2*t/dec(delta)).ln()
c2 = (8*m*n/dec(delta)).ln() + 1
d1, d2 = 2*nL, 2*m*n
first = (1 - F(nL, n)) * meta
upper = dec(empirical) + ((dec(first)+c1)/d1).sqrt() + ((dec(kl+hyper)+c2)/d2).sqrt()
assert dec(lower) > upper and dec(lower) - upper > D('0.0439')
print('Theorem 4.1; (9) p. 13, (10), (11), (12), (13) p. 14, (28) p. 16')
print(m, n, nL, k, delta, ar, m*m, d1, d2, 'range:', 20, n-20)
print('empirical, minimum true, maximum KL:', empirical, lower, dec(kl))
print(f'c1={c1:.6f}, c2={c2:.6f}, upper={upper:.6f}, gap > 0.0439')
print('success probability:', int(upper >= dec(lower)), '<', 1-delta)
print('OK')
