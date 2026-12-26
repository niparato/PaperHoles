from fractions import Fraction as F
from itertools import product

states = (0, 1)
windows = list(product(states, repeat=2))
initial = (F(1, 2), F(1, 2))
gamma = F(1, 2)
alpha = F(1, 2)
# One action, always taken; reward zero in either state.
policy = (1, 1)
reward = (0, 0)
assert sum(initial) == 1 and min(initial) >= 0 and 0 < gamma < 1
assert all(policy[s] == 1 and reward[s] == 0 for s in states)
E = {(i, j): (1-j, j) for i, j in windows}
d = len(E[windows[0]])


def dist2(x, y):
    return sum((a-b)**2 for a, b in zip(x, y))


assert all(dist2(x, (0, 0)) == 1 for x in E.values())
diameter2 = max(dist2(x, y) for x in E.values() for y in E.values())
def check(params):
    kernels = {r: [(1-r, r) for s in states] for r in params}
    laws, means, losses = [], [], []
    for r, K in kernels.items():
        for s in states:
            assert min(K[s]) > 0 and sum(K[s]) == 1
            for u, J in kernels.items():
                assert sum(abs(K[s][j]-J[s][j]) for j in states) == 2*abs(r-u)
                if r == u:  # identity representation
                    assert K[s] == J[s]
        marginal = tuple(sum(initial[s]*policy[s]*K[s][i] for s in states) for i in states)
        assert all(row == marginal for row in K)
        law = {(i, j): marginal[i]*policy[i]*K[i][j]*policy[j] for i, j in windows}
        assert sum(law.values()) == 1 and min(law.values()) > 0
        laws.append(law)
        means.append(tuple(sum(law[w]*E[w][k] for w in windows) for k in range(d)))
        pairs = {(w, v): law[w]*law[v] for w, v in product(windows, repeat=2)}
        mismatch = sum(p for (w, v), p in pairs.items() if E[w] != E[v])
        loss = sum(p*dist2(E[w], E[v]) for (w, v), p in pairs.items())
        assert mismatch == 2*r*(1-r) and loss == 2*mismatch
        assert means[-1] == (1-r, r)
        losses.append(loss)
        print(r, list(law.values()), means[-1], mismatch, loss)

    S = {w for w in windows if all(K[w[0]][w[1]] > 0 for K in kernels.values())}
    assert all(sum(law[w] for w in S) == 1 > alpha > 0 for law in laws)
    P, Q = laws
    tv = sum(abs(P[w]-Q[w]) for w in windows)/2
    gap2 = dist2(*means)
    ratio2 = gap2/tv**2
    align = sum(losses)/len(losses)
    assert ratio2 <= diameter2 and ratio2 > align
    return laws, means, losses, tv, gap2, ratio2, align


laws, means, losses, tv, gap2, ratio2, align = check((F(1, 4), F(3, 4)))
assert tv == F(1, 2) and gap2 == F(1, 2)
assert losses[0]/2 == F(3, 8)
assert losses[0] == losses[1] == align == F(3, 4)
assert ratio2 == diameter2 == 2 > align
print('TV, squared mean gap, squared ratio, alignment:', tv, gap2, ratio2, align)
# (A.65): right side 2 sqrt(alignment) (sqrt(1/2) + sqrt(d/alpha)) / TV.
laws, means, losses, tv, gap2, ratio2, align = check((F(1, 100), F(99, 100)))
assert tv == F(98, 100) and losses[0] == losses[1] == align == F(396, 10000)
assert d/alpha == 2**2
# (sqrt(1/2) + 2)^2 = 9/2 + 2 sqrt(2) < 15/2 since sqrt(2) < 3/2, so the squared right side is below 2.
assert 4*align*F(15, 2)/tv**2 < 2 == ratio2
right = 2*float(align)**0.5*(0.5**0.5+2)/float(tv)
print('Theorem A.2, p. 20, (A.56)-(A.57); p. 21, (A.65): parameters 1/100, 99/100, TV', float(tv),
      'alignment', float(align), f'right side {right:.2f}', 'squared ratio', ratio2)
# (A.59)-(A.60): compute the two regions using their own centroids.
params = (F(1, 16), F(15, 16))
laws, means, losses, *_ = check(params)
regions = []
for r, law, mean, loss in zip(params, laws, means, losses):
    radius2 = d*loss/alpha
    distances = {w: dist2(E[w], mean) for w in windows}
    assert all(x == 2*(w[1]-r)**2 for w, x in distances.items())
    region = {w for w, x in distances.items() if x <= radius2}
    mass = sum(law[w] for w in region)
    assert radius2 == mass == F(15, 16) > 1-alpha/2
    assert set(distances.values()) == {F(1, 128), F(225, 128)}
    assert {w[1] for w in region} == {int(r > F(1, 2))}
    regions.append(region)
    print('(A.59)-(A.60)', r, radius2, mass, *sorted(set(distances.values())))
assert not regions[0] & regions[1]

limit = F(1, 2)/6
assert limit == F(1, 12)
print('epsilon below', limit)
for eps in (F(1, 16), F(1, 100), F(1, 10000)):
    assert 0 < eps < limit
    (P, Q), _, _, tv, gap2, ratio2, align = check((eps, 2*eps))
    overlap = sum(min(P[w], Q[w]) for w in windows)
    assert 0 < tv <= 2*eps and overlap == 1-tv
    assert gap2 == 2*eps**2 and ratio2 >= F(1, 2)
    assert align == 6*eps-10*eps**2 < 6*eps < F(1, 2)
    print('epsilon, TV, overlap, squared ratio, alignment:', eps, tv, overlap, ratio2, align)
print('OK')
