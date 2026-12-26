from fractions import Fraction as F
from itertools import product
from math import isclose, pi, sqrt

print('Theorem 4.1, Section 4.4, (15)-(16); Corollary 4.2; Definition A.3')
print('Algorithm 1 lines 14-21; pp. 12-13, (26), (27), (30), (31)')
X = (-1, 1)
b, eps = F(1, 10), F(1, 10**6)
assert 0 < b < 1 and eps > 0
print(f'beta, gamma = {b}/sqrt(k), epsilon = 10^-6')
G = 4
# h and its derivative on the three successive intervals
pieces = [(lambda z: -4*z-4, lambda z: -4),
          (lambda z: z*z, lambda z: 2*z),
          (lambda z: 4*z-4, lambda z: 4)]
for i, z in enumerate((-2, 2)):
    for j in (0, 1):
        assert pieces[i][j](z) == pieces[i+1][j](z)
# Constant tail slopes and affine middle derivative: endpoints suffice.
slopes = [pieces[0][1](-2), pieces[1][1](-2), pieces[1][1](2), pieces[2][1](2)]
assert slopes == sorted(slopes) and max(map(abs, slopes)) <= G
f, g = {}, {}
for w in X:
    z = w + F(1, 4)
    h, dh = pieces[0 if z < -2 else 2 if z > 2 else 1]
    f[w], g[w] = h(z), dh(z)
    print(w, f[w], g[w])

M0 = v0 = 0
B = max(map(abs, g.values()))
V = B**2
assert abs(M0) <= B and 0 <= v0 <= V
# Multi-affine updates attain extrema at corners, including all k via 0 <= a <= b.
aligned = []
for w, a, old, v in product(X, (0, b), (-B, B), (0, V)):
    M = a*old + (1-a)*g[w]
    new_v = a*v + (1-a)*g[w]**2
    assert abs(M) <= B and 0 <= new_v <= V
    aligned.append(w*M)
low = min(aligned)
assert low == (1-b)*min(w*g[w] for w in X) - b*B
cap = 3*b
assert b*b*(V+eps) < cap**2 and low > cap > b
print(f'|M| <= {B}, v <= {V}, wM >= {low}, thresholds <= {b} or < {cap}')
for start in X:
    M1 = b*M0 + (1-b)*g[start]
    rhs = b*G + (1-b)*abs(M0)
    assert abs(M1) > rhs
    print(f'(26): {abs(M1)} > {rhs}')
    # The strict corner bound forces a flip at every step in both methods.
    pair = (start, -start)
    assert all(w in X and abs(w) <= 1 for w in pair) and -pair[-1] == start
    best = min(X, key=f.get)
    regret = sum(f[w] for w in pair) - 2*f[best]
    assert best == -1 and regret == 1
    avg = regret / 2
    assert 0 < avg <= G*(max(X)-min(X))
    for power in (F(1, 2), F(3, 4)):
        assert 1-power > 0 and avg > 0
        print(f'R_T/T = {avg}; R_T/T^({power}) = {avg} T^({1-power})')
# First moment as in (26), with the shifted loss.
for w in X:
    z = w + F(1, 2)
    assert abs(z) <= 2
    f[w], g[w] = pieces[1][0](z), pieces[1][1](z)
    assert g[w] == 4*(w == 1)-1
loss_gap = f[1]-f[-1]
V = max(d*d for d in g.values())
assert loss_gap == 2 and V == 9
# pi < 22/7; either threshold is strictly below b_k.
assert (F(22, 7)/10)**2 * (V+eps) < 1
lo, hi = sorted(w*g[w] for w in X)
# b_(k-1)/b_k <= sqrt(2) < 2; for k >= 4 it is at most sqrt(4/3).
C = 2 + hi
assert lo == 1 and C == 5 and F(4, 3) <= (1+lo/C)**2
print(f'gap={loss_gap}, v <= {V}, gamma=pi*b_k/10, eventual |M| <= {C} b_k')
for start, temporal in product(X, (False, True)):
    w, M, v, tau = start, M0, v0, 0
    regret = gradients = previous = correction = 0
    for k in range(1, 1001):
        a = float(b)/sqrt(k)
        old = M
        assert w*old <= tau
        d = int(g[w])
        M = (1-a)*old+a*d
        v = a*v+(1-a)*d*d
        tau = pi*a/10*(sqrt(v+float(eps)) if temporal else 1)
        assert 0 < tau < a and w*M != tau
        assert -abs(old)+a <= w*M <= C*a
        regret += int(f[w]-f[-1])
        gradients += d
        previous += old
        if k > 1:
            correction += old*(1/a-1/prev_a)
        assert gradients == 2*regret-k
        assert isclose(gradients, previous+M/a-correction, abs_tol=1e-10)
        prev_a = a
        if w*M > tau:
            w = -w
print('OK')
