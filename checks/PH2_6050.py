from fractions import Fraction as F
from itertools import product

# Edges of G; each variable also has its own independent error term (no shared error terms).
G = {'Z': '', 'H': '', 'W': 'ZH', 'X': 'ZW', 'Y': 'XH'}


def reach(step, start):
    seen, todo = set(), list(start)
    while todo:
        for v in step(todo.pop()):
            if v not in seen:
                seen.add(v)
                todo.append(v)
    return seen


def descendants(g, s):
    return reach(lambda a: [v for v in g if a in g[v]], s)


def ancestors(g, s):
    return reach(lambda a: g[a], s)


def separated(g, a, b, given, path=()):
    """d-separation (Definition 2, p. 5): every path from a to b is blocked by the set `given`."""
    path = path or (a,)
    last = path[-1]
    if last == b:
        return False
    for n in g:
        if n in path or not (n in g[last] or last in g[n]):
            continue
        if len(path) > 1:
            collider = path[-2] in g[last] and n in g[last]
            opened = bool(({last} | descendants(g, last)) & set(given))
            if not (opened if collider else last not in given):
                continue
        if not separated(g, a, b, given, path + (n,)):
            return False
    return True


# Hypotheses of Theorem 8 for the treatment X, the response Y and the inputs p(z,h,w), p(w,x,y)
assert ancestors(G, 'Y') | {'Y'} == set(G)
no_edges_into_X = {**G, 'X': ''}
pruned = {v for v in 'ZHW' if separated(no_edges_into_X, v, 'Y', 'X')}
assert pruned == {'Z'}
assert descendants(G, 'X') == {'Y'}  # (a)
interventions = conditioning = set()
assert interventions | conditioning <= set(G) - pruned  # (b)
retained_children = {v for v in set(G) - pruned if 'Z' in G[v]}
assert retained_children & {'X'} == {'X'}  # (c): only X_S = {X}, and X has its own error term
print('Theorem 8 (p. 9): pruned set', pruned, 'conditions (a), (b), (c) hold')

# P(Y=1 | x, h) in the two models, for h = x and for h != x
half, flip = F(1, 2), F(1, 4)
models = {1: (F(1, 4), F(3, 4)), 2: (F(5, 8), F(1, 8))}


def joint(model, do_x=None):
    out = {}
    for z, h, w, x, y in product((0, 1), repeat=5):
        p = half * half * (1 - flip if w == z ^ h else flip)
        if do_x is None:
            p *= 1 - flip if x == z ^ w else flip
        else:
            p *= int(x == do_x)
        t = models[model][h != x]
        out[z, h, w, x, y] = p * (t if y else 1 - t)
    return out


def marginal(dist, names):
    out = {}
    for k, p in dist.items():
        key = tuple(k['ZHWXY'.index(n)] for n in names)
        out[key] = out.get(key, 0) + p
    return out


J = {m: joint(m) for m in models}
low = min(min(J[m].values()) for m in models)
assert low == F(1, 256) and all(sum(J[m].values()) == 1 for m in models)
print('Definition 4 (p. 6): smallest p(z,h,w,x,y) =', low)
for names in ('ZHW', 'WXY'):
    assert marginal(J[1], names) == marginal(J[2], names)
hwx, wx = marginal(J[1], 'HWX'), marginal(J[1], 'WX')
agree = {hwx[x, w, x] / wx[w, x] for w, x in wx}
assert agree == {F(3, 4) ** 2 + F(1, 4) ** 2}
print('P(H=X | w,x) =', *agree)
wxy, pw = marginal(J[1], 'WXY'), marginal(J[1], 'W')
seen = {wxy[w, x, 1] / wx[w, x] for w, x in wx}
q = F(5, 8)
assert seen == {q * a + (1 - q) * b for a, b in models.values()}
print('both models: P(Y=1 | w,x) =', *seen, ' inputs p(z,h,w) and p(w,x,y) agree')

effect = {m: {marginal(joint(m, x), 'Y')[1,] for x in (0, 1)} for m in models}
assert effect == {1: {F(1, 2)}, 2: {F(3, 8)}}
print('P(Y=1 | do(x)) in model 1:', *effect[1], ' in model 2:', *effect[2])

# After pruning: W closes the only back-door path, so sum_w p(y|x,w) p(w) is the effect in every model on G'
G1 = {v: ''.join(p for p in G[v] if p not in pruned) for v in G if v not in pruned}
assert G1 == {'H': '', 'W': 'H', 'X': 'W', 'Y': 'XH'}
assert separated({**G1, 'Y': 'H'}, 'X', 'Y', 'W') and separated({**G1, 'X': ''}, 'W', 'X', '')
assert not separated({**G, 'Y': 'H'}, 'X', 'Y', 'W')  # the same step is not allowed in G
formula = {sum(wxy[w, x, 1] / wx[w, x] * pw[w,] for w in (0, 1)) for x in (0, 1)}
assert formula == {F(7, 16)}
print("identifiable from (G', I'): the formula gives", *formula)
off = {abs(e - f) for m in models for e in effect[m] for f in formula}
assert off == {F(1, 16)}
print('it misses the effect by', *off, 'in both models')

# Proof and repair
assert 'W' not in pruned | {'X'} and 'Z' in G['W']
print('step 1 (p. 30): W is outside X and Z, and its equation contains Z')
assert retained_children == {'W', 'X'}  # no error term is a parent of both
print("condition (c) with X replaced by V': no common error term for", sorted(retained_children))
print('Section 7.1 (p. 21): the pruned variable has the single retained child R, whose own error term suffices')
print('OK')
