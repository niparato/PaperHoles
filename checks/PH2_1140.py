import math
from fractions import Fraction as F

# Actions a,b,c and states u,v,t. The third feature is constant.
features = [(0, 1, 0), (0, 1, 1), (0, 0, 0)]
mu = [(0, 1), (2, 2)]
n = 2 * 10**12
delta = 0.1
assert all(x in (0, 1) for phi in features for x in phi)
assert all(all(x in range(3) for x in m) for m in mu)
# Every feature/map pair gives a normalized deterministic transition.
for phi in features:
    for mapping in mu:
        for x in phi:
            p = [int(j == mapping[x]) for j in range(3)]
            assert sum(p) == 1 and min(p) >= 0
# Both true and selected features attain maximum likelihood at stage 1;
# all features attain it at stage 2, where their values are e1.
true, bad, const = features
observed = (0, 1)
assert all(mu[0][true[i]] == mu[0][bad[i]] == i for i in observed)
assert true[2] == 0 and bad[2] == 1
# Norm and span conditions follow from one-hot features and maps.
assert max(sum(int(j == x) for j in range(2)) for phi in features for x in phi) == 1
assert max(sum(1 for j in mapping if j == state) for mapping in mu for state in range(3)) <= 2
# The infimum of neighborhood fractions for a,b,c is 1/2 for 0<=nu<2.
for i in range(3):
    fractions = [F(sum(phi[i] == phi[j] for j in observed), 2) for phi in features]
    assert min(fractions) == F(1, 2)
C = math.log(3 / delta * 2) / (n * 2)
nu = 2 * C
assert 0 < nu < 2 and abs(F(1, 2) * nu - C) < 1e-25
# Lemma 3.2: squared TV at c is one, empirical error is zero.
empirical = sum(F(int(mu[0][true[i]] != mu[0][bad[i]]), 2) for i in observed)
lemma_rhs = 4 * nu + float(empirical / F(1, 2))
assert empirical == 0 and lemma_rhs < 1
# Theorem 4.1 / Algorithm 2, c=1, lambda=1; l1, l2 = phi^T Lambda^{-1} phi (norm of p. 7).
e1 = 2 * math.sqrt(math.log(2 * 3 / delta * 2) / (n * .5))
e2 = 2 * math.sqrt(math.log(2 * 3 / delta * 2) / n)
beta = 2 * math.sqrt(math.log(4 * 2 * 2 * n / delta) / n)
l1 = n / (n / 2 + 1)
l2 = n / (n + 1)
v = max(0, 1 - 2 * (beta + e2) * math.sqrt(l2) - 2 * e2)
qa = max(0, n / (n + 2) * v - 2 * (beta + e1) * math.sqrt(l1) - 2 * e1)
qc = max(0, .25 - 2 * (beta + e1) * math.sqrt(l1) - 2 * e1)
rhs = 4 * (e1 + (beta + e1) * math.sqrt(l1) + e2 + (beta + e2) * math.sqrt(l2))
assert qa > qc and rhs < .25
assert F(5, 4) - 1 == F(1, 4)
# Corrected (3): points must be close to c in phi and in the learned feature.
common = min(sum(phi[2] == phi[j] and bad[2] == bad[j] for j in observed) for phi in features)
assert common == 0
print('Theorem 4.1 (p. 7); Lemma 3.2 (p. 6)')
print('delta = 1/10; n = 2000000000000')
print('Q(a) = about %.8f; Q(c) = about %.8f' % (qa, qc))
print('theorem RHS = about %.8f' % rhs)
print('Lemma 3.2: 1 > about %.12g' % lemma_rhs)
print('corrected density at (s,c) for nu < 2: %d' % common)
print('OK')
