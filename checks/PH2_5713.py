from fractions import Fraction as F

T = 64
K = E = eta_g = 1
eta, beta, gamma, alpha, eps = F(1, 8), F(1, 2), F(1, 2), F(1, 10), F(1, 1000)
L, sigma, G, H, rho, c = 1, 0, 0, 0, 0, F(1, 2)
w0 = F(1)
weights = [F(1, 2)] * 2
loss = [F(1, 2)] * 2  # coefficients of w**2
N = len(loss)
assert sum(weights) == 1 and all(p == F(1, N) for p in weights)
assert len(set(loss)) == 1
f = sum(p*a for p, a in zip(weights, loss))
# Gradients are linear through the origin; compare their coefficients for all w.
grad = [2*a for a in loss]
g = 2*f
oracle = [[s] for s in grad]  # deterministic, one sample per client
assert f > 0 and max(map(abs, grad + [g])) <= L
for s, samples in zip(grad, oracle):
    assert sum(samples)/len(samples) == s
    assert sum((x-s)**2 for x in samples)/len(samples) == 0 <= sigma**2
assert sum((s-g)**2 for s in grad)/N == 0 <= min(G**2, H**2)
assert 0 <= rho <= c/L and c < 1
assert 0 < eta == F(1, 8*L*K) and 0 <= gamma < 1
assert alpha > 0 and eps > 0 and 0 < beta < 1 and T > 0
assert K == E == 1 and eta_g*K == 1
print('Theorem 5.5, Assumptions 5.1-5.4, Algorithm 1 p. 24')
print('T, eta, beta, gamma, alpha, epsilon:', T, eta, beta, gamma, alpha, eps)

# Compute the first two rounds directly, including both clients.
w = w0
h0 = b0 = F(0)
h, b = [h0] * N, [b0] * N
for t in range(2):
    start = [w] * N
    avg = sum(b)/N
    update = [-eta*(oracle[i][0]*x + beta*(x-w) + beta*h[i] + avg-b[i])
              for i, x in enumerate(start)]
    agg = sum(p*u for p, u in zip(weights, update))
    hn = [a-u/(eta_g*K) for a, u in zip(h, update)]
    wn = w + agg + eta_g*beta*sum(a-z for a, z in zip(hn, b))/N
    v = [wn-w-u for u in update]
    scale = alpha*sum(map(abs, v))/N
    bn = [gamma*z + scale*x/(abs(x)+eps) for z, x in zip(b, v)]
    assert len(set(hn)) == len(set(bn)) == 1
    assert -agg == eta*(w+h[0]/2) and scale == abs(v[0])/10
    assert wn == w+agg/2+(h[0]-b[0])/2 and v[0] == (hn[0]-b[0])/2
    if t == 1:
        left = (agg+eta*K*g*w)**2
        right = eta**2*K*L**2*sum((x-w)**2 for x in start)/N
        assert left == (eta*beta*h[0])**2 == F(1, 16384) > right == 0
        print('Lemma 3 p. 18, (49)-(51): h, left, right:', h[0], left, right)
    w, h, b = wn, hn, bn

# Exact induction certificate instead of iterating the nonlinear fractions.
# d = dw*w + dh*h; h' = h+d; w' = w-r*d+s*(h-b).
dw, dh = eta*g, eta*beta
s = eta_g*beta
r = 1-s
cap = F(1, 2)  # b <= cap*h
assert dw > 0 and dh >= 0 and r > 0 and 0 < cap <= 1
# h' >= h >= b implies 0 <= v <= s*h'; v/(v+eps) lies in [0,1].
assert s > 0 and gamma*cap + alpha*s < cap
print('bias coefficients:', gamma*cap, alpha*s)
# q = w+r*h cancels d; q'-q = s*(h-b).
assert r == F(1, 2) and s*(1-cap) >= 0
A, B = 1-r*dw, s*(1-cap)-r*dh
assert A > 0 and B >= 0 and A+B >= 1  # h >= w
threshold = w0/(1+r)  # h < w implies q < (1+r)*w
floor = A*threshold
assert w0 >= floor == F(5, 8) > 0
assert 0 <= b0 <= cap*h0 and w0+r*h0 >= w0
print('w coefficients, threshold, floor:', A, B, threshold, floor)
gap = f*w0**2 - f*0**2
assert F(sigma**2, K) == eta**2*K**2*(G**2+sigma**2) == 0
numerator = 4*gap/(eta*K)
lower, upper = (g*floor)**2, numerator/T
assert lower > upper and lower-upper == F(9, 64)
print('gap, numerator, lower, upper, shortfall:', gap, numerator, lower, upper, lower-upper)

# Line 15 of Algorithm 1 (and p. 5) with the ascent sign for (4): h' = h-d.
def ascent(rate, rounds, unit=10**60):
    w, h, b = w0, h0, b0
    path = [(w, h)]
    for _ in range(rounds-1):
        d = dw*w + dh*h
        hn = h - d
        wn = w - d + rate*beta*(hn-b)
        v = wn - w + d
        bn = gamma*b + alpha*abs(v)*v/(abs(v)+eps)
        w, h, b = (F(round(x*unit), unit) for x in (wn, hn, bn))
        path.append((w, h))
    return path

# A round multiplies the rounding errors by at most 2 (17/16 for the small rate).
assert 2**64 * 64 < 10**22 and F(17, 16)**256 * 256 < 10**10
path = ascent(F(eta_g), T)
assert 0 < g*path[3][0] < F(1, 2) and F(1, 2)**2 == upper
print('line 15, ascent sign, p. 5: eta_g, T, w_3, right side:', eta_g, T, round(float(path[3][0]), 4), upper)
rate, T2 = F(1, 1000), 256
path = ascent(rate, T2)
least, left, right = min(w for w, h in path), min((g*w)**2 for w, h in path), numerator/T2
assert min(w-h for w, h in path) > F(9, 10) and abs(path[-1][0]+path[-1][1]/2) < F(1, 100)
assert least > F(3, 10) and left > F(9, 100) > right == F(1, 16)
print('ascent sign: eta_g, T, bounds, right side:', rate, T2, F(3, 10), F(9, 100), right)
print('least w, left side:', round(float(least), 4), round(float(left), 4))
# beta = 0: w' = (1-dw)*w for either sign and rate.
assert (1-dw)**(2*(T-1)) < upper and (1-dw)**(2*(T2-1)) < right
print('OK')
