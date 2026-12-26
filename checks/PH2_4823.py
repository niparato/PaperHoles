from decimal import Decimal as D, getcontext

getcontext().prec = 60
eps = D('1e-55')
gamma, d, C = map(D, ('0.7', '0.001', '6.1'))
lam = tau = D(1)/4
alpha, beta = lam + tau, lam/(lam + tau)
v = (5, 4, 1, -3, -5, -4, -1, 3)
n = len(v)
a, b = D('0.1'), D('0.9')
h = D(1)/20
r = (alpha*((1-gamma)*C + a.ln() + beta),
     alpha*((1-gamma)*C + b.ln() + beta*h))
assert 0 < gamma < 1 and lam > 0 and tau > 0 and alpha == beta == D('0.5')
assert all(0 < x < 1 for x in r)
print('gamma,d,C,alpha,beta,a,b,1/20:', gamma,d,C,alpha,beta,a,b,h)
print('rewards:', *(f'{x:.6f}' for x in r))
W = [alpha*(C+d*x) for x in v]
q = [a*(-(1-gamma)*d*x).exp() for x in v]
pi = [(x, 1-x) for x in q]
psi = [[w+alpha*x.ln() for x in row] for w,row in zip(W,pi)]
knots = []
for t in range(n):
    i, j = (t+1)%n, (t+2)%n
    knots.append((pi[t][1].ln(), -h+(d*(v[i]-gamma*v[j])+(pi[i][1]/b).ln())/beta))
knots.sort()
gap = min(z-y for (_,y),(_,z) in zip(knots,knots[1:]))
slack = min(y-x for x,y in knots)
print('minimum increment, slack:', gap, slack)
assert gap > D('0.00059') and slack > D('0.048')
print('strict lower bounds: 0.00059 0.048')
knots = [(D(-2), D(-1)), *knots, (D(0), D(0))]
assert all(x < u and y <= z for (x,y),(u,z) in zip(knots,knots[1:]))
assert all(x <= y <= 0 and abs(y) <= 1 for x,y in knots)


def F(x):
    if x <= -2:
        return D(-1)
    for (u,y),(w,z) in zip(knots,knots[1:]):
        if x <= w:
            return y+(z-y)*(x-u)/(w-u)
    return D(0)


def g(x):
    return min(2,max(-2,x))


V = [alpha*sum((x/alpha).exp() for x in row).ln() for row in psi]
A = [[x-w for x in row] for row,w in zip(psi,V)]
pol = [[(x/alpha).exp() for x in row] for row in A]
bonus, future = [], []
for t,row in enumerate(pol):
    assert abs(V[t]-W[t]) < eps and abs(sum(row)-1) < eps
    assert all(0 < p < 1 and abs(p-u) < eps for p,u in zip(row,pi[t]))
    assert all(-2 < x < 0 and g(x)==x for x in A[t])
    entropy = -sum(p*p.ln() for p in row)
    bonus.append(alpha*entropy + sum(p*g(x) for p,x in zip(row,A[t])))
    future.append(sum(p*(z-g(x)) for p,z,x in zip(row,psi[t],A[t])))
    assert abs(bonus[t]) < eps and abs(future[t]-V[t]) < eps
    assert all(abs(z-lam*D('0.5').ln()) <= 1/(1-gamma) for z in psi[t])

for t,row in enumerate(pol):
    dest = ((t+1)%n,(t+2)%n)
    rhs = gamma*sum(p*bonus[j] for p,j in zip(row,dest))
    for prev in ([D('0.5')]*2, pol[t-1]):
        kl = sum(p*(p/u).ln() for p,u in zip(row,prev))
        assert lam*kl > rhs and kl >= 0
    for m,j in enumerate(dest):
        x = A[t][m]
        base = r[m]+gamma*V[j]
        updated = r[m]+beta*alpha*F(x/alpha)+gamma*future[j]
        assert base+beta*x <= updated <= base
        assert abs(updated-psi[dest[0]][m]) < eps
        # Q obtained by undoing the policy shift, versus the Bellman target.
        diff = psi[dest[0]][m]-lam*row[m].ln()-base
        assert abs(diff-beta*(alpha*F(x/alpha)-x)) < eps and diff > 0

assert len(set(W)) == n and max(W)-min(W) == D('0.005')
print('period, range:', n, (max(W)-min(W)).normalize())
t = 2
lhs = V[t+1]-V[t]
rhs = gamma*sum(p*(V[t+i+1]-V[t+i]) for i,p in enumerate(pol[t]))
assert lhs < rhs and abs(lhs+4*alpha*d) < eps
assert abs(rhs+gamma*alpha*d*(4*q[t]+2*pi[t][1])) < eps
print(f'(11); Lemma B.12 p. 19 and B.8 p. 15: {lhs:.3f} < {rhs:.8f}')
print('OK')
