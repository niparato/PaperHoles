from sympy import Rational as R, symbols, diff, expand, simplify, exp, limit, oo

print('Theorem 5.1 (Assumption 2), Theorem 5.2 (p. 6), G.1-G.4 (pp. 28-29), Lemma G.13 (pp. 36-37), (80)')
x, y, a, h, v, H, eta = symbols('x y a h v H eta')
signs = (-1, 1)
m = len(signs)
s = K = alpha = rho = mu = beta = 1
gamma = R(1, 2)
x0 = 1
c0 = dict.fromkeys(signs, 0)
v0 = 0
loss = {i: (x+i)**2/2 for i in signs}
F = sum(loss.values())/m
g = diff(F, x)
star = 0
assert g.subs(x, star) == 0 and expand(F-F.subs(x, star)) == x**2/2
noise = heterogeneity = lag = 0
for i, f in loss.items():
    grad = diff(f, x)
    sample = x+i  # sole sample
    assert sample == grad
    noise = max(noise, expand((sample-grad)**2))
    heterogeneity += expand((grad-g)**2)/m
    lag += (c0[i]-grad.subs(x, star))**2
    assert expand(f.subs(x,y)-f-grad*(y-x)-mu*(y-x)**2/2) == 0
    assert expand(grad.subs(x,y)-grad-beta*(y-x)) == 0
assert noise == 0 and heterogeneity == 1
D2 = (x0-star)**2 + R(lag, 2*m*beta**2)
prefactor = m*mu*D2/s
rate = R(s,m)+R(mu,beta)
assert D2 == R(3,2) and prefactor == 3 and rate == R(3,2)
cap = min(R(1,beta*K*alpha), R(s,mu*m*K*alpha))
Tmin = max(R(beta,mu), R(m,s))
e = R(1,81)
assert 0 < e <= cap == R(1,2) and Tmin == 2
assert 0 <= rho <= 1 and 0 < gamma <= 1 and 1 <= s <= m
assert alpha >= 1 and e <= min(R(1,81*beta*K*alpha), R(s,15*mu*m*K*alpha))
print('variance, heterogeneity, D^2, prefactor, exponent coefficient:', noise, heterogeneity, D2, prefactor, rate)
print('step, cap, minimum rounds:', e, cap, Tmin)


def step(x, c, v, i, eta):
    local = x-eta*(x+i-c[i]+v)
    new = c.copy()
    new[i] = simplify(c[i]-v+(x-local)/eta)
    assert new[i] == x+i
    return x+alpha*(local-x), new, v+gamma*(new[i]-v)


def controls(c, v):
    return (c[1]-c[-1])*R(1,2)-1, sum(c.values())*R(1,2)-v


h0, q0 = controls(c0, v0)
assert (h0,q0,x0) == (-1,0,1)
q = a-v
c = {i: a+i*(1+h) for i in signs}
means = [0]*4
for i in signs:
    X, C, V = step(x,c,v,i,eta)
    B, Q = controls(C,V)
    assert expand(X-((1-eta)*x+eta*(q+i*h))) == 0
    assert expand(B-(h+i*(x-a))/2) == 0
    assert expand(Q-(q-i*(1+h))/2) == 0
    for j, term in enumerate((B,Q*(H-i),X*(H-i),(H-i)**2)):
        means[j] += term/m
expected = [h/2,(q*H+1+h)/2,(1-eta)*x*H+eta*(q*H-h),H**2+1]
assert all(expand(u-w)==0 for u,w in zip(means,expected))
t = symbols('t', integer=True, nonnegative=True)
r = -2**(-t)
b = 1-(t+1)*2**(-t)
assert r.subs(t,0)==h0 and b.subs(t,0)==q0
assert simplify(r.subs(t,t+1)-r/2)==0
assert simplify(b.subs(t,t+1)-(b+1+r)/2)==0
assert simplify(b-r-(1-t*2**(-t)))==0
floor = (b-r).subs(t,1)
assert floor == R(1,2) and x0 >= floor
lower = floor**2/(2*(t+1))
assert limit(lower/(prefactor*exp(-rate*t)), t, oo) == oo
print('gap lower bound:', lower, 'ratio to exponential tends to infinity')
pairs = [(i,j) for i in signs for j in signs]
opposite = R(sum(i != j for i,j in pairs), len(pairs))
for i,j in pairs:
    mean = (loss[i]+loss[j])/2
    optimum = -R(i+j,2)
    assert expand(mean-mean.subs(x,optimum)-(x-optimum)**2/2) == 0
    if i != j:
        assert mean == F
iid_lower = opposite*lower
assert opposite == R(1,2) and simplify(iid_lower*(t+1)) == R(1,16)
print('opposite signs:', opposite, 'unconditional gap lower bound:', iid_lower)
state = x0,c0,v0
for _ in range(2):
    state = step(*state, 1, e)
x2,c2,v2 = state
_,q2 = controls(c2,v2)
updates = [step(*state,i,e)[0]-x2 for i in signs]
actual = sum(updates)/m
claimed = -e*sum(x2+i for i in signs)/m
assert q2 == -R(1,2) and actual == -e*(x2-q2) != claimed
print('q2, actual, claimed, difference:', q2, actual, claimed, actual-claimed)
print('OK')
