import math
from fractions import Fraction

K, alpha, T = 4, Fraction(1, 2), 4096
loss = (0, 1, 1, 1)
gaps = tuple(x - min(loss) for x in loss)
C = 0
beta = Fraction(8*K, 1) / (1-alpha)
gamma = max(6, 48 * math.sqrt(float(alpha/(1-alpha))))
d = 2
assert K >= 1 and T >= 4*K and 0 < alpha < 1
assert all(0 <= x <= 1 for x in loss)
assert gaps == (0, 1, 1, 1) and gaps.count(0) == 1 and C == 0
assert all(Fraction(loss[i] - loss[0]) == gaps[i] for i in range(K))
assert beta == 64 and gamma == 48 and d == 2
n = math.floor(K*math.log(T))
assert n < T and all(0 < K*math.log(T)/t <= 1 for t in range(n+1,T+1))
harmonic = sum((Fraction(1, t) for t in range(n+1,T+1)), Fraction())
regret_per_uniform = sum(gaps, Fraction())/K
A = K*math.log(T)*float(harmonic)*float(regret_per_uniform)
b = (K-1)**(1-float(alpha))*K**float(alpha)/(float(alpha)*(1-float(alpha)))
assert math.isclose(b, 8*math.sqrt(3))
assert regret_per_uniform == Fraction(3,4)
assert n == 33 and round(A,3) == 119.933
# Integral comparison establishes the lower bound used for the infinite family.
assert float(harmonic) >= math.log((T+1)/(n+1))


# Modified rule: reservoir probability min(2K/t, 1), and m_{t,i} is the latest reservoir loss of arm i.
# In a round t > 2K arm i then gets a new stored loss with probability 2/t, independently over t.
def source_weights(k, horizon):
    """Sum over t of P(m_{t,i} is the loss of round s); key 0 is the loss stored in the first 2k rounds."""
    now, total = {0: Fraction(1)}, {}
    for t in range(2*k+1, horizon+1):
        for s, p in now.items():
            assert s == 0 or p == Fraction(2*(s-1), (t-1)*(t-2))
            total[s] = total.get(s, 0) + p
        now = {s: p*(1-Fraction(2, t)) for s, p in now.items()}
        now[t] = Fraction(2, t)
    return total


def squared_errors(losses):
    """Exact E sum_{t>2k} ||l_t - m_t||^2 and the total variation Q."""
    horizon, k = len(losses), len(losses[0])
    mean = [Fraction(sum(row[i] for row in losses), horizon) for i in range(k)]
    Q = sum((row[i]-mean[i])**2 for row in losses for i in range(k))
    total = Fraction()
    for i in range(k):
        first = max(t for t in range(1, 2*k+1) if t % k == i)       # Algorithm 4 starts with I_t = t mod K + 1
        m1, m2 = Fraction(losses[first-1][i]), Fraction(losses[first-1][i]**2)
        for t in range(2*k+1, horizon+1):
            x, p = losses[t-1][i], Fraction(2, t)
            total += x*x - 2*x*m1 + m2
            m1, m2 = (1-p)*m1 + p*x, (1-p)*m2 + p*x*x
    return total, Q


for k in (4, 5, 9):
    total = source_weights(k, 150)
    assert total.pop(0) <= 2*k and max(total.values()) <= 2
# ||l-m||^2 <= 2||l-mean||^2 + 2||m-mean||^2 turns these weights into 2Q + 2(2Q + 2K*K) = 6Q + 4K^2.
examples = {
    'first half 1, then 0': [[int(t < 100)]*4 for t in range(200)],
    'alternating': [[(t+i) % 2 for i in range(4)] for t in range(200)],
    'first 12 rounds 1, then 0': [[int(t < 12)]*4 for t in range(200)],
}
errors = {name: squared_errors(rows) for name, rows in examples.items()}
assert all(total <= 6*Q + 4*4**2 for total, Q in errors.values())
for k in (4, 10, 100):
    for horizon in (4*k, 10**3, 10**5):
        rounds = 2*k + 2*k*sum(1/t for t in range(2*k+1, horizon+1))
        first_term = min((k-1)**(1-a)*k**a/(a*(1-a)) for a in (i/100 for i in range(1, 100)))*math.log(horizon)
        assert rounds <= 2*k*(1+math.log(horizon)) <= first_term
print('Theorem 7 p. 10, Definition 1 p. 5, Appendix D.3 p. 41, equations (14), (15) and (70)')
print('K=4, alpha=1/2, beta_1=64, gamma=48, d=2, C=0; T >= 16')
print('T=4096, n=33, reservoir regret about 119.933')
print('Equation (70): E[A] =', A, '<=', K*math.log(T)*float(harmonic))
print('Claim expression: 8 sqrt(3) ln(T) + sqrt(8 sqrt(3)) =', b*math.log(T)+math.sqrt(b))
print('Modified rule: source weights at most 2 per round and 2K for the start; at most 2K(1+ln T) reservoir rounds')
for name, (total, Q) in errors.items():
    print(f'  {name}: E sum ||l_t-m_t||^2 = {float(total):.3f} <= 6Q+4K^2 = {float(6*Q+64):.3f}')
print('OK')
