import math

eta = 141 / 250
angle = 2 * math.pi / 100
v = [0.1, -0.1, 0.0]
omega = 8 * math.sin(math.pi / 100) / eta

def rotate(x, k=1):
    a = angle * k
    c, s = math.cos(a), math.sin(a)
    m = sum(x) / 3
    cross = [(x[2]-x[1])/math.sqrt(3), (x[0]-x[2])/math.sqrt(3), (x[1]-x[0])/math.sqrt(3)]
    return [c*x[i] + (1-c)*m + s*cross[i] for i in range(3)]

def softmax(x):
    z = sum(math.exp(a) for a in x)
    return [math.exp(a)/z for a in x]

def reward(p):
    ell = [math.log(max(x, 1/4)) - y for x, y in zip(p, v)]
    u = rotate(ell)
    return [0.5 + (x-y)/eta for x, y in zip(u, ell)]

def dot(x, y):
    return sum(a*b for a,b in zip(x,y))

pmin = 1/(1+2*math.exp(2/5))
bound_r = 2*math.sin(math.pi/100)/eta * (math.sqrt(2/3)*math.log(4)+math.sqrt(2)/10)
step_bound = 1/(1+math.sqrt(2)*omega)
lower = math.sqrt(3)*math.sin(math.pi/100)/(20*eta)
theorem = math.sqrt(3*(1+math.sqrt(2)*omega)/(0.25*10**7))
assert pmin > 1/4 and bound_r < 0.2 and eta < step_bound
assert lower > theorem
ps = [softmax([v[i]-rotate(v,t)[i] for i in range(3)]) for t in range(101)]
gaps = []
for t in range(100):
    p, pn = ps[t], ps[t+1]
    r = reward(p)
    assert min(p) >= pmin and all(0 < x < 1 for x in r)
    nxt = softmax([math.log(p[i])+eta*r[i] for i in range(3)])
    assert max(abs(a-b) for a,b in zip(nxt,pn)) < 1e-14
    gap = max(r)-dot(p,r)
    assert gap >= lower
    gaps.append(gap)
assert max(abs(a-b) for a,b in zip(ps[0],ps[100])) < 1e-14
p, pn = ps[50], ps[51]
r, rn = reward(p), reward(pn)
value_change = dot(pn,rn)-dot(p,r)
z = sum(p[i]*math.exp(eta*(r[i]-dot(p,r))) for i in range(3))
lemma_rhs = math.log(z)/eta
assert value_change < lemma_rhs
# Fixed points of (5): the actions in use have equal rewards.
# All three in use: ell(p)-v is constant, so ell_1 > ell_3 > ell_2 and only p_2 could be clipped; that would give p_2 > 1/4.
star = softmax(v)
assert min(star) > 1/4 and max(reward(star))-min(reward(star)) < 1e-14
assert 1-(math.exp(0.2)+math.exp(0.1))/4 > 1/4
# Two in use: along an edge the reward difference changes by at most 2*omega per unit of p, so a grid decides.
grid, edge = 2000, 1.0
for i, j in ((0, 1), (0, 2), (1, 2)):
    for k in range(grid+1):
        p = [0.0]*3
        p[i], p[j] = k/grid, 1-k/grid
        r = reward(p)
        edge = min(edge, abs(r[i]-r[j]))
assert edge > 0.03 > omega/grid
print('Theorem 4, page 6; Lemma 8, page 21')
print('eta = 141/250 = 0.564; period = 100; T = 10^7')
print(f'omega_r = 8 sin(pi/100)/eta = {omega:.8f}; omega_p = 0')
print(f'reward deviation bound = {bound_r:.8f} < 0.2; p minimum bound = {pmin:.8f} > 1/4')
print(f'step bound = {step_bound:.6f}')
print(f'regret lower bound = {lower:.9f}; theorem upper bound = {theorem:.9f}')
print(f'difference in bounds = {lower-theorem:.9f}')
print(f'period average regret = {sum(gaps)/100:.8f}')
print(f'Lemma 8 at t=50: value change = {value_change:.9f}; log(Z)/eta = {lemma_rhs:.9f}')
print(f'fixed points of (5): softmax(v) and the three vertices; smallest reward difference on an edge = {edge:.6f}')
print('OK')
