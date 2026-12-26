from fractions import Fraction as F
from math import erfc, factorial, isqrt, log, sqrt

import numpy as np

print('Theorem 4.11, p. 6; Assumptions 4.2, 4.7-4.10; Lemmas C.1, C.3, p. 19')
mu, eta, lam, tau, noise = 10, 1, 1, 2, 1
shape = scale = 1
r0, r1 = 2, F(1, 4)
lo, hi = F(1, 2), 2
# Taylor lower bound on exp(tau); sum of the two geometric tails.
exp_lower = sum(F(tau**j, factorial(j)) for j in range(5))
off = 2 / (exp_lower - 1)
assert off == F(1, 3)
w_min = (1 - off) / (1 + off)
q_max = eta + lam * 2 * 2
k_min = w_min**2 / q_max
k_max = F(2, eta)  # column sum bound times row sum bound / eta
bias = mu * noise / (noise + k_max)
assert k_min == F(1, 20) and bias == F(10, 3)
print('Q upper', q_max, 'W lower', w_min, 'K lower', k_min, 'bias lower', bias)

mass0 = 1 - F(1, eta * r0**2)
threshold = mu - r1
tail = threshold**2 / (2 * k_max)
assert mass0 == F(3, 4) and tail == F(1521, 64)
assert lo**2 < noise < hi**2 and lo > r1
res0, res1 = mu + hi + r0, lo - r1
upper, lower = F(res0**2, 2), res1**2 / 2
ratio = isqrt(upper // lower)
assert upper == 98 and lower == F(1, 32) and ratio**2 == upper / lower > 1
assert scale > 0 and tail > log(ratio)
print('truth', mu, 'mean threshold', threshold, 'tail exponent', tail)
print('residuals', res0, res1, 'likelihood coefficients', upper, lower)
print(f'posterior bound: {1/mass0} * {ratio}^({2*shape}+n) * exp(-{tail} n)')

for n in (3, 8, 32, 128):
    x = np.arange(n)
    dist = abs(x[:, None] - x)
    adj = (dist == 1).astype(int)
    deg = adj.sum(axis=1)
    D = np.diag(deg) - adj
    I = np.eye(n)
    truth = np.full(n, mu)
    assert adj.sum() == 2*(n-1) and deg.max() == 2
    assert np.linalg.matrix_rank(D) == n-1
    assert truth @ D @ truth == 0 <= 1
    assert truth @ truth == mu**2*n
    def rms(v):
        return np.linalg.norm(v) / np.sqrt(n)
    for l, t in ((lam, tau), (0.1, 0.01), (10, 1)):
        Q = eta*I + l*D
        H = np.exp(-t*dist**2)
        s = H.sum(axis=1)
        W = H / s[:, None]
        K = W @ np.linalg.solve(Q, W.T)
        tol = 1e-10
        assert t > 0 and np.linalg.eigvalsh(Q).min() >= eta-tol
        assert s.min() >= s[0]-tol and s.max() <= 2*s[0]+tol
        assert np.all(W >= 0) and np.allclose(W.sum(axis=1), 1)
        assert W.sum(axis=0).max() <= 2+tol
        assert np.diag(K).max() <= 1+tol and np.trace(K) <= n+tol
        assert np.linalg.eigvalsh(K).max() <= k_max+tol
        assert K.sum()/n**2 <= k_max/n+tol
        if (l, t) == (lam, tau):
            assert np.linalg.eigvalsh(Q).max() <= q_max+tol
            assert s.max()-1 < off and np.linalg.eigvalsh(H).min() >= 1-off
            assert np.linalg.svd(W, compute_uv=False).min() >= w_min
            assert np.linalg.eigvalsh(K).min() >= k_min
            V = np.linalg.inv(np.linalg.inv(K) + I/noise)
            A = V/noise
            assert np.allclose(A, K @ np.linalg.inv(K+I))
            actual = rms((A-I) @ truth)
            assert actual >= bias > 1/np.sqrt(n)
            print(n, 'conditional bias', actual, 'vs n^(-1/2)', 1/np.sqrt(n))
    log_bound = -log(mass0)-n*tail+(shape+n/2)*log((scale+n*upper)/(scale+n*lower))
    assert log_bound <= -log(mass0)+2*shape*log(ratio)-n*(tail-log(ratio)) < 0
    # Scalar constant model: posterior precision and weights on observations.
    variance = 1 / (1 + F(n, noise))
    assert variance == variance/noise == F(1, n+1)
    assert variance + n*variance**2/noise + (mu*variance)**2 <= F(2+mu**2, n)

# Alternating signs maximize path energy. Normalize a block sum by sqrt(m).
for m in (2, 4, 9, 64):
    n = m*m
    amplitude_sq = F(1, 4*m)
    energy = (m-1)*4*amplitude_sq
    assert energy == F(m-1, m) < 1
    mean_sq = m**2*amplitude_sq/m
    var = F(m*noise, m)
    assert mean_sq == F(1, 4) and var == 1
    p = erfc(sqrt(mean_sq/(2*var)))/2
    cutoff = F(1, 4)
    assert p - cutoff > 0
    cost = m*amplitude_sq
    assert cost == F(1, 4)
    rms_sq = cutoff*m*cost/n
    assert rms_sq == F(1, 4)**2 / isqrt(n)
    assert rms_sq*n == F(m, 16)  # grows faster than any log power
    print(n, 'energy max', energy, 'sign error', p, 'probability lower', p-cutoff,
          'RMS lower', sqrt(rms_sq), '= n^(-1/4)/4')
print('OK')
