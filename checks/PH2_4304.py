from decimal import Decimal as D, getcontext

getcontext().prec = 50
C = N = T = K = tau = local = 1
b = d = global_rate = 10**6
c3 = c4 = 1
delta = D(10)**-5
q = D(N) / C
eps = min(D('0.5'), D(c3) / 2)
assert 1 <= N <= C and 1 <= b <= d and T > 0 and K > 0
assert local > 0 and global_rate > 0 and tau > 0 and c3 > 0 and c4 > 0
assert 0 < eps <= c3*q*D(T).sqrt() and 0 < delta < 1
minimum = c4*q*tau**2*D(T).sqrt()*(2*q*T/delta).ln()/(D(b).sqrt()*eps)
sigma2 = c4*(2/delta).ln()/(D(b).sqrt()*eps)
assert sigma2 >= minimum > 0
print('Theorem 3.1, Definition 2.2, Lemma 2.1, Algorithm 3 p. 31')
print(f'b=10^6 ({b}), delta=10^-5 ({delta}), epsilon={eps}, variance={sigma2:.11f}')

# Each record stores the coefficient of e_1 and the unused label.
left, right = [((1, 0),)], [((0, 0),)]
assert len(left) == len(right) == C and sum(x != y for x, y in zip(left, right)) == 1

def update(data):
    ((x, _),) = data[0]
    # The derivative of theta_1*x is x at every local step.
    change = sum(local*x for _ in range(K)) / D(local)
    clipped = max(-tau, min(change, tau))
    assert abs(change) <= tau and clipped == x
    return clipped

for v in (1/D(b), 1/D(b).sqrt()):
    a = b*v
    # Gaussian second and fourth moments give the moments of ||R e_1||^2.
    mean_s = b*v
    var_s = b*(3*v**2 - v**2)
    assert mean_s/a == 1 and var_s/a**2 == D(2)/b
    def moments(data):
        x = update(data)
        scale = D(global_rate)*local/(N*b*a)
        mean = scale*x*mean_s
        variance = scale**2*(x*x*var_s + sigma2*mean_s) + 1/D(b*a)**2
        # E[(R e_1)^T y] versus an independent matrix applied to y.
        reused = b*x*v
        fresh = b*D(0)*(x*D(0) + D(0))
        print('a, reused, fresh, mean, variance:', a, reused, fresh, mean, variance)
        assert reused == a*x and (reused != fresh) == (data == left)
        return mean, variance

    m, var = moments(left)
    n, var0 = moments(right)
    assert m == 1 and n == 0 and var - var0 == D(2)/b
    assert var0 == sigma2/a + 1/(b*a)**2
    threshold = D(1)/2
    assert n < threshold < m
    lower = 1 - var/(m-threshold)**2
    upper = var0/(threshold-n)**2
    gap = lower - eps.exp()*upper
    print(f'P_D >= {lower}, P_Dprime <= {upper}, gap about {gap:.10f}')
    excess = D('0.7413')
    assert gap - delta > excess > 0
    print('violation exceeds', excess)

# T = 2 with R hidden and only the averaged sketches released: condition (5) is still not enough.
# N = C = n, global rate n*G. Client 1 is as above. The loss of clients 2..n depends only on the first
# coordinate t of the model; its slope is 1 for t <= -2G/3, 0 for t >= -G/3 and between 0 and 1 elsewhere.
# After round 1, U = -t/G has mean 1 on D and 0 on D', so the updates of round 2 add up to n*e_1 or to 0.
# Event: n*||second sketch||^2/(b*sigma^2) > 1 + r/2 with r = n/(b*sigma^2). Chebyshev in both rounds.
n, b2, G = 1000, D(10)**14, D(10)**6
s2 = c4*D(2).sqrt()*(4/delta).ln()/(b2.sqrt()*eps)
assert eps <= c3*D(2).sqrt()
r = n/(b2*s2)
start = 9/G**2  # chance that t <= -G/3 already before round 1
miss = start + 9*(2/b2 + n*s2 + 1/G**2) + 8*(1 + r)**2/(b2*r**2)
false_alarm = start + 9*(n*s2 + 1/G**2) + 8/(b2*r**2)
gap2 = 1 - miss - eps.exp()*false_alarm
print(f'T=2, sketches only, N=C={n}, b=10^14: gap at least {gap2:.4f}')
assert gap2 > D('0.88') > delta
print('OK')
