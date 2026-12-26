from decimal import Decimal as D, getcontext

getcontext().prec = 60
S = range(3)
succ = ((0, 2), (1, 2), (0, 1))
R = (1, 1, 0)
gamma, beta = D('0.5'), 1
nu = (0, 0, 1)
theta = (0, 0, 0)
P = [[D(pair.count(i))/2 for i in S] for pair in succ]
I = [[D(int(i == j)) for j in S] for i in S]


def mul(A, B):
    return [[sum(A[i][h]*B[h][j] for h in S) for j in S] for i in S]


def close(x, y):
    assert abs(x-y) < D('1e-50'), (x, y)


assert 0 < gamma < 1 and beta > 0 and sum(nu) == 1 and min(nu) >= 0
assert all(0 <= r <= 1 for r in R)
assert all(sum(row) == 1 and min(row) >= 0 for row in P)
assert all(P[i][j] == P[j][i] for i in S for j in S)
assert min(map(min, mul(P, P))) > 0
print('Theorem 4.7; p. 17 (25)-(27), p. 18 (32)')
T = Bprod = I
x = z = D(1)
for k in range(9):
    if k:
        # (25): the preceding product's row sums are proportional to M_{i+1}.
        B = [[P[i][j]*sums[j] for j in S] for i in S]
        Bprod = mul([[v/sum(row) for v in row] for row in B], Bprod)
        c = beta*gamma**(-k)
        A = [[(c*R[i]).exp()*v/(c.exp()/2) for v in P[i]] for i in S]
        T = mul(A, T)
        x, z = x+z, 2*D(-2**k).exp()*x
        assert 0 < z/x <= 2*D(-2**k).exp()
    sums = list(map(sum, T))
    for i, expected in enumerate((x, x, z)):
        close(sums[i]/expected, 1)
        for j in S:
            close(T[i][j]/sums[i], Bprod[i][j])
    gap = [Bprod[0][j]-Bprod[1][j] for j in S]
    for g, target in zip(gap, (1, -1, 0)):
        close(g, target/x)
    assert gap[0] > 0  # identical rows would give zero
    weights = [[v*D(beta*t).exp() for t, v in zip(theta, row)] for row in T]
    cond = []
    for s, pair in enumerate(succ):
        w = [sum(weights[i]) for i in pair]
        p, q = [v/sum(w) for v in w]
        diff = [beta*(u/w[0]-v/w[1]) for u, v in zip(*(weights[i] for i in pair))]
        scores = [[h*v for v in diff] for h in (q, -p)]
        for j in S:
            close(p*scores[0][j]+q*scores[1][j], 0)
        if s == 2:
            close(p, D('0.5'))
            for a, sign in enumerate((1, -1)):
                for v, t in zip(scores[a], (1, -1, 0)):
                    close(v, sign*t/(2*x))
        else:
            enter = z/(x+z)
            close(q, enter)
        cond.append(sum(prob*sum(v*v for v in row) for prob, row in zip((p,q), scores)))
    # Discounted flow into state 3: m = (1-gamma)*nu[2] + gamma*(1-m)*enter.
    m = ((1-gamma)*nu[2]+gamma*enter)/(1+gamma*enter)
    close(cond[0], cond[1])
    close(cond[2], 1/(2*x*x))
    variance = m*cond[2]+(1-m)*cond[0]
    assert variance >= (1-gamma)/(2*x*x)

# L/x_k <= exp(sum_{j>=k} 2 exp(-2^j)); successive terms at most halve.
upper = x*(4*D(-2**k).exp()).exp()+D('1e-48')
lower = x-D('1e-48')
limit = (1-gamma)*nu[2]/(2*x*x)
close(variance, limit)
assert (1-gamma)*nu[2]/(2*upper**2) > 0  # every geometric bound has limit zero
for l in (lower, upper):
    assert f'{l:.6f}' == f'{x:.6f}'
    assert f'{1/(4*l*l):.6f}' == f'{limit:.6f}'
print(f'L about {x:.6f}, variance limit about {limit:.6f} versus 0')
print('OK')
