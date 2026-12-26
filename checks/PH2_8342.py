from sympy import symbols, exp, log, simplify, expand_log, diff

batches = ({((1, 0), 1)}, {((1, 1), -1)})
assert all(len(b) == 1 for b in batches) and batches[0].isdisjoint(batches[1])
(x1, y1), (x2, y2) = [next(iter(b)) for b in batches]
assert y1 != y2 and {y1, y2} == {-1, 1}
f = lambda x: x[0]
epsilon = 1
distance = abs(f(x1) - f(x2))
assert distance == 0 and distance <= epsilon
print('feature distance:', distance)

t, s1, s2, r = symbols('t s1 s2 r', real=True)

def model(x):
    weights = {1: exp(t * f(x)), -1: exp(0)}
    return {y: w / sum(weights.values()) for y, w in weights.items()}

p = model(x1)
assert p == model(x2) and simplify(sum(p.values())) == 1
assert all(q.is_positive for q in p.values())
u1, u2 = [-log(model(x)[y]) for x, y in [(x1, y1), (x2, y2)]]
for u, y in [(u1, y1), (u2, y2)]:
    assert simplify(exp(u) - (1 + exp(-y*t))) == 0
    print('loss:', log(simplify(exp(u))))
d1, d2 = [simplify(diff(u, t)) for u in (u1, u2)]
assert d1.is_negative and d2.is_positive
assert simplify(d1 + p[-1]) == simplify(d2 - p[1]) == 0
print('loss derivatives:', d1, d2)

theta = 0 + s1 + s2
u1, u2 = [expand_log(u).subs(t, theta) for u in (u1, u2)]
assert simplify(u2 - u1 - theta) == 0
print('loss difference:', simplify(u2 - u1))
P = u1 + s2
for s, u, offset in [(s1, u1, s2), (s2, u2, -s1)]:
    assert simplify(P - u - offset) == 0
    residual = simplify((P.subs(s, r) - P) - (u.subs(s, r) - u))
    print(s, 'potential change minus loss change:', residual)
    assert residual == 0

# Repair: the same samples with f(x) = max(0, x_1 + c) and logits (w f(x) + b, 0); c, w and b are all trained.
start, u = (0, 0, 0), (1, 1, -1)

def logit(k, x):
    c, w, b = [v + k * d for v, d in zip(start, u)]
    return w * max(0, x[0] + c) + b

assert logit(0, x1) == logit(0, x2) == 0
assert all(logit(k, x) > 0 for k in (1, -1) for x in (x1, x2))
# Sample 1 adds u, sample 2 adds -u, sample 1 takes u back, sample 2 takes -u back.
for (x, y), old, new in [((x1, y1), 0, 1), ((x2, y2), 1, 0), ((x1, y1), 0, -1), ((x2, y2), -1, 0)]:
    change = log(1 + exp(-y * logit(new, x))) - log(1 + exp(-y * logit(old, x)))
    print('repair, loss change of the moving sample:', change, '=', change.evalf(5))
    assert change < 0
print('OK')
