from fractions import Fraction as F
from itertools import product

print('Assumption 2.1; Lemma 4.1; Theorems 5.4, 5.6; equations (10), (11), (13), (14), (15); pp. 4, 5, 6, 16, 17')
g = F(1, 2)
P = {'s': {'x': g, 'y': g}, 'x': {'y': 1}, 'y': {'x': 1}}
r = {'s': 0, 'x': 0, 'y': 1}
assert 0 < g < 1 and P.keys() == r.keys()
for row in P.values():
    assert row.keys() <= P.keys() and min(row.values()) > 0 and sum(row.values()) == 1
assert min(r.values()) == 0 and max(r.values()) == 1
# One action. Solve the alternating cycle and verify all Bellman equations.
Q = {'y': (r['y'] + g*r['x'])/(1-g*g)}
Q['x'] = r['x'] + g*Q['y']
Q['s'] = g*sum(p*Q[z] for z, p in P['s'].items())
for u in P:
    assert Q[u] == r[u] + g*sum(p*Q[z] for z, p in P[u].items())
    for v in P:
        assert r[u]+r[v]+g*sum(p*q*(Q[a]+Q[b]) for a,p in P[u].items()
                               for b,q in P[v].items()) == Q[v]+Q[u]
print('gamma, values', g, *(f'{z}={q}' for z,q in Q.items()))

E = 4
initial = dict.fromkeys(P, F(0))

def paths(u, prob, q, history, updates):
    if len(history) == E:
        yield prob, history, updates
        return
    for v, p in P[u].items():
        value = r[u] + g*q[v]
        yield from paths(v, prob*p, {**q, u: value}, history+u,
                         updates + ([value] if u == 'x' else []))

runs = list(paths('s', F(1), initial, '', []))
assert sum(p for p,_,_ in runs) == 1
mu = Q['x']
alpha = initial['x'] - mu

def prediction(d):
    return mu + alpha*g**d

for p,h,x in runs:
    assert len(x) == h.count('x') > 0
    print(h, p, 'x updates', *(str(t) for t in x), 'D.5 predicts', prediction(len(x)))
    assert x[-1] == F(1,2)
    assert (x[-1] == prediction(len(x))) == (len(x) == 2)
first = sum(p*x[0] for p,_,x in runs)
assert first == F(1,4) != prediction(1)
print('first x mean vs (11)', first, prediction(1))

mass = mean_mu = mean_alpha = actual = expected = F(0)
for (p,_,x), (q,_,y) in product(runs, repeat=2):
    d, e = len(x), len(y)
    a, b, c = g**d, g**e, g**(d+e)
    if d != e:
        m = (b*x[-1]-a*y[-1])/(b-a)
        slope = (x[-1]-y[-1])/(a-b)  # prior count zero
        mass += p*q
        mean_mu += p*q*m
        mean_alpha += p*q*slope
        w, v = (b-c)/(b-a), (c-a)/(b-a)
        assert d+e == 3 and prediction(d+e) == F(7,12)
        assert prediction(d+e)-(m+c*slope) == F(1,12)
    else:
        w = v = F(1,2)
    assert w+v == 1
    out = w*x[-1]+v*y[-1]
    assert out == F(1,2)
    print('counts, weights, aggregate, prediction, gap', d,e,w,v,out,prediction(d+e),prediction(d+e)-out)
    actual += p*q*out
    expected += p*q*prediction(d+e)
assert mass == F(1,2)
mean_mu /= mass
mean_alpha /= mass
assert mu-mean_mu == F(1,6) and mean_alpha == 0 != alpha
assert expected == F(55,96) > actual
print('unequal probability, estimates, targets, mu gap', mass, mean_mu, mean_alpha, mu, alpha, mu-mean_mu)
print('unconditional', actual, expected, expected-actual)
print('OK')
