from fractions import Fraction as F
from math import ceil

edges = dict(a='su', d='ut', e='sv', b='vt', c='uv')
vertices = set(''.join(edges.values()))
paths = ('ad', 'eb', 'acb')


def routes(u):
    if u == 't':
        yield ''
    for i, (v, w) in edges.items():
        if v == u:
            for rest in routes(w):
                yield i + rest


assert set(routes('s')) == set(paths)
M = 3
h = 1 - F(1, M)
tau = F(3, 4)
Z = (1, 1, -1, -1)
p = F(1, len(Z))
assert 0 < tau < 1 and 1 - tau == p
mult = {i: tuple(1 + (h if i in 'ad' else -h)*z for z in Z) for i in 'adbe'}
mult['c'] = (F(2),) + (F(2, 3),)*3
base = dict(a=1, b=1, c=F(1, 10), d=1, e=1)
coef = {i: M-1 if i in 'ab' else 0 for i in edges}


def mean(x):
    return p*sum(x)


def cvar(x):
    # (4) is piecewise linear with breakpoints at the observations.
    return min(t + mean([max(y-t, 0) for y in x])/(1-tau) for t in x)


def conditional(x):
    var = sorted(x)[ceil(tau*len(x))-1]
    tail = [y for y in x if y >= var]
    return sum(tail)/len(tail)


print('Edge multipliers and SCVaR from (10) and (16):')
scaled = {}
for i, x in mult.items():
    assert min(x) > 0 and mean(x) == 1 and max(x) > min(x)
    assert base[i] > 0 and coef[i] >= 0  # positive nondecreasing continuous hinge square model
    # In (16) the standard deviation cancels; the top quarter is one state.
    scaled[i] = (max(x)-mean(x))/mean(x)
    assert scaled[i] == cvar(x)/mean(x)-1 == (1 if i == 'c' else h)
    print(i, base[i], *(str(v) for v in x), 'SCVaR', scaled[i])
S = max(scaled.values())
bound = 1 + S*ceil(F(len(vertices)-1, 2))
assert len(vertices) == 4 and bound == 3


def evaluate(q, neutral):
    assert min(q) >= 0 and sum(q) == 1
    flow = {i: sum(f for r, f in zip(paths, q) if i in r) for i in edges}
    l = {i: base[i]+coef[i]*max(2*v-1, 0)**2 for i, v in flow.items()}
    assert l['a'] == l['b'] == (1 if neutral else M)
    x = [tuple(sum(l[i]*mult[i][j] for i in r) for j in range(len(Z))) for r in paths]
    mu = list(map(mean, x))
    risk = list(map(cvar, x))
    alt = list(map(conditional, x))
    for cost in ([mu] if neutral else [risk, alt]):
        assert all((f > 0) == (v == min(cost)) for f, v in zip(q, cost))
    if neutral:
        assert mu == [2, 2, F(21, 10)]
    else:
        assert all(l['a']*a+l['b']*b == 2*M for a, b in zip(mult['a'], mult['b']))
        assert risk[0] == risk[1] == (M+1)*(2-F(1,M)) == 2*M+h
        assert risk[2] == 2*M+F(1,5) and risk[0]-risk[2] == F(4,5)-F(1,M) > 0
        assert alt[:2] == risk[:2] and alt[2] == mu[2] < risk[2]
    C = sum(f*m for f,m in zip(q,mu))
    print('means', *mu, 'CVaR', *risk, 'conditional', *alt, 'C', C)
    return flow, l, C


z, _, Cz = evaluate((F(1,2), F(1,2), 0), True)
x, l, Cx = evaluate((0, 0, 1), False)
assert all(max(x[i], z[i]) > 0 for i in edges)
assert Cz == 2 and Cx == 2*M+F(1,10)
ratio = Cx/Cz
assert ratio == M+F(1,20) == F(61,20) > bound
print('ratio', ratio, 'bound', bound, 'excess', ratio-bound)
walk = 'svut'
rhs = 0
for i, u, v in zip('ecd', walk, walk[1:]):
    light = x[i] <= z[i]
    assert edges[i] == (u+v if light else v+u)
    rhs += (1+S)*l[i] if light else -l[i]
assert rhs == F(39,10) < Cx
print('Lemma 5', Cx, '>', rhs)
tails = [{j for j,y in enumerate(mult[i]) if y == max(mult[i])} for i in 'ab']
assert tails[0].isdisjoint(tails[1])
print('OK')
