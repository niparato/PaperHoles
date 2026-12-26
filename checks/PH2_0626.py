from fractions import Fraction as F

T = w = d = 1
m = ell = F(2)
l1, l2 = F(10), F(1, 100)
tau, u, prediction, past, D1 = F(0), F(1), F(1), F(0), F(0)
assert T == w == d == 1 and l1 > 0 and l2 > 0
assert u == prediction and past == D1 == tau == 0
# f(z)=z^2 has f''=2, hence the strong convexity and smoothness constants.
hessian = F(2)
assert m <= hessian <= ell and m > 0
tracking_switch = F(1, (w + 1)**2) + l2
best = F(0)
assert 0 <= best <= 1 and tracking_switch > 0
iga = l1*u/(tracking_switch+l1)
assert 0 <= iga <= 1 and (tracking_switch+l1)*iga == l1*u
# D1=0 and prediction differs from BEST, so clipping returns BEST for theta>0.
assert abs(prediction-best) > D1
clipped = best
cort = l1*clipped/(tracking_switch+l1)
assert cort == best
cost = lambda x: tracking_switch*x*x+l1*(x-u)**2
cc, ci = cost(cort), cost(iga)
ratio = cc/ci
eta = F(2, (w+1)**2)+m*l1+2*l2
coef = 2*l1*l2*ell**2/(m*eta*(eta-m*l1))
limit = 1+coef
assert eta > m*l1 and ratio > limit
beta = (cort-best)/(iga-best)
assert beta == 0
for name, x in [('13/50',tracking_switch), ('500/513',iga), ('10',cc), ('130/513',ci), ('513/13',ratio), ('513/25',eta), ('250/6669',coef)]:
    assert str(x) == name
    print(name)
print('39.46154', format(float(ratio), '.5f'))
print('1.03749', format(float(limit), '.5f'))
print('Theorem 8 p. 10; proof p. 34; lambda_2=1/100')

# Repair: long bounded runs with the same parameters, tau_t such that BEST repeats IGA's last action, u_t = x_t +- 1.
def act(prev, tau, target, weight):
    # argmin_x ((x+prev)/2-tau)^2 + weight*(x-target)^2 + l2*(x-prev)^2 for w = 1
    return (tau/2-prev/4+weight*target+l2*prev)/(F(1, 4)+weight+l2)

extra = (1+4*l2+l1*ell/2)*(l1*ell/eta)**2         # additive term without the factor (1+1/eps); R = 1 here
# pi, pb, pc: last actions of IGA, BEST, CoRT; D2 = D_t^2; moved = sum of |u_t - truncated target|
for theta in (F(1), F(2), F(50)):
    pi = pb = pc = D2 = moved = F(0)
    sums = [F(0)]*3
    for t in range(200):
        tau_t = pi
        x = act(pi, tau_t, F(0), F(0))
        u_t = x+(-1)**t
        v = u_t
        if (u_t-x)**2 >= theta**2*D2:
            v = x+theta*{0: 0, 1: 1}[D2]*(u_t-x)     # D_t is 0 or 1 whenever the target is truncated here
        i, c = act(pi, tau_t, u_t, l1), act(pi, tau_t, v, l1)
        step = lambda a, b: ((a+b)/2-tau_t)**2+l1*(a-u_t)**2+l2*(a-b)**2
        costs = [step(i, pi), step(x, pb), step(c, pc)]
        assert costs[1]/costs[0] >= ratio             # BEST loses the factor in every round
        D2_next = D2+(u_t-x)**2-(v-x)**2/theta**2
        assert D2_next >= D2                          # D_t never decreases
        moved, D2 = moved+abs(u_t-v), D2_next
        sums = [a+b for a, b in zip(sums, costs)]
        pi, pb, pc = i, x, c
    assert moved <= 1
    for e in (F(1, 100), F(1, 10), F(1), F(10)):
        assert sums[2] <= (1+e)*sums[0]+(1+1/e)*extra
    assert sums[2] < sums[1]
still = act(F(0), F(0), F(0), l1)                     # u_1 = 0: IGA stays at zero and pays nothing
assert still == 0 and tracking_switch*still**2+l1*(still-0)**2 == 0
print('repair: the bound with the additive term holds on these runs; BEST loses at least 513/13 in every round')
print('uses Lemma 11, Proposition 10, Lemma 13')
print('OK')
