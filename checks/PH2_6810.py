from sympy import (S, diff, exp, expand, expand_log, factor, factorial, integrate, limit,
                   log, oo, pi, simplify, solve, sqrt, summation, symbols)

t = symbols('t', positive=True)
z, y = symbols('z y', real=True)
k = symbols('k', integer=True, nonnegative=True)


def normal(u, v):
    return exp(-u**2/(2*v))/sqrt(2*pi*v)


def integral(expr, u=z):
    return simplify(integrate(expr, (u, -oo, oo)))


rate = S.One
px = exp(-rate)*rate**k/factorial(k)
py = normal(y, 1)
prior = normal(z, t**2)
assert summation(px, (k, 0, oo)) == integral(py, y) == integral(prior) == 1
joint = px*py*prior
xy = integral(joint)
x, by = integral(xy, y), summation(xy, (k, 0, oo))
assert simplify(x - px) == simplify(by - py) == 0
post_x = simplify(integral(joint, y)/x)
post_y = simplify(summation(joint, (k, 0, oo))/by)
qx = qy = prior
assert post_x == qx and post_y == qy
assert simplify(joint - px*post_y*by) == simplify(joint - py*post_x*x) == 0
mean = integral(z*qx)
v = integral((z-mean)**2*qx)
assert mean == 0 and v.is_positive and limit(v, t, 0, dir='+') == 0

product = qx*post_y
assert product == qy*post_x
q = simplify(product/integral(product))
w = integral(z**2*q)
assert integral(q) == 1 and simplify(q-normal(z, w)) == 0


def kl(r, s):
    # E under N(0,r) of the log density ratio against N(0,s).
    return simplify((log(s/r) + r/s - 1)/2)


joint_kl = 2*kl(w, v)
cross = 2*kl(v, v)
assert cross == 0 and joint_kl.is_positive
print('Theorem 3.1 (10), Theorem B.1 p. 17 (29)-(30)')
print('second moment:', v, 'product variance:', w, 'KL sums:', joint_kl, cross)
a, b, m = 1, 0, 1
d = (mean-mean)**2 + abs(v+v)
match = -m/(1+exp(a*d-b)) - (1-m)/(1+exp(-a*d+b))
print('distance:', d, 'matching limit:', limit(match, t, 0))
weights = (1, 1, 1)
h = log(2*pi)/2
bounds = (1+h, h, 1)  # order in (4)
assert all(c > 0 for c in bounds) and all(l > 0 for l in weights)
for obs in (0, 1):
    data = {k: obs, y: 0}
    assert 0 <= obs <= 1 and 0 <= data[y] <= 1
    prob = px.subs(k, obs)
    assert limit(prob, t, 0) > 0  # contradicts (30)
    losses = [simplify(-log(p.subs(data))) for p in (xy, xy/by, xy/x)]
    assert all(simplify(g-c) == 0 for g, c in zip(losses, (bounds[0], bounds[2], bounds[1])))
    rx, ry = -log(prob), -log(py.subs(data))
    assert simplify(losses[0]-rx-ry) == 0
    total = match + sum(l*g for l, g in zip(weights, losses))
    upper = match + weights[0]*(rx+ry+joint_kl) + weights[1]*(rx+kl(v, v)) + weights[2]*(ry+kl(v, v))
    assert simplify(upper-total-joint_kl) == 0
    print('data:', data, 'Poisson mass:', prob, 'reconstruction:', rx, simplify(ry))
    for objective in (total, upper):
        value = simplify(limit(objective, t, 0, dir='+'))
        assert value.is_finite and value < oo
        print('limit:', value, float(value))
# (11): the label is independent of the input pair. Allow any score logit.
print('Theorem 3.1 (11), Theorem B.1 p. 18 (35)-(37), (38)')
u = symbols('u', real=True)
score = 1/(1+exp(-u))
reverse = score.subs(u, -u)
assert simplify(score+reverse) == 1
bits = (0, 1)
law = {(i, j, label): S.Half**3 for i in bits for j in bits for label in bits}
assert sum(law.values()) == 1
expected = 0
outputs = {}
for i in bits:
    neural = normal(z-i, 1)
    outputs[i] = integral(z*neural)
    assert outputs[i] == i and integral((z-i)**2*neural) == 1
    for j in bits:
        assert law[i,j,0] == law[i,j,1]
        expected -= simplify(law[i,j,1]*score + law[i,j,0]*reverse)
assert expected == -S.Half
mass = {i: sum(p for (x0, _, _), p in law.items() if x0 == i) for i in bits}
assert all(p == S.Half for p in mass.values())
entropy = -sum(p*log(p) for p in mass.values())
conditional = -sum(p*log(p/sum(mass[j] for j in bits if outputs[j] == outputs[i]))
                   for i, p in mass.items())
info = entropy-conditional
eta = symbols('eta', positive=True)
assert conditional == 0 and info == entropy == log(2) and entropy < info+eta
print('matching minimum:', expected, 'conditional entropy:', conditional, 'information:', info)

# (12): identity on the compact interval, with constant behavior.
print('Theorem 3.1 (12), Theorem B.1 p. 19 (43)-(44)')
n = symbols('n', integer=True, positive=True)
points = (S.Zero, 1/n)
offset = symbols('offset', integer=True, nonnegative=True)
assert all(r.is_nonnegative and (1-r.subs(n, offset+1)).simplify().is_nonnegative
           for r in points) and points[0] != points[1]
gap = abs(points[1]-points[0])
assert gap.is_positive and limit(gap, n, oo) == 0
uniform = S.One
assert integrate(uniform, (u, 0, 1)) == 1
log_sum = sum(log(uniform.subs(u, r)) for r in points)
assert limit(log_sum, n, oo) == 0 > -oo
print('distance:', gap, 'log density sum:', log_sum)

# Repair of (10): matching loss plus (8) on data in which every x has one behavior.
print('Theorem 3.1 (10), finite margin for encoders that ignore their inputs')
pairs = ((0, -1), (2, -1), (1, 0), (3, 2))
assert len({i for i, _ in pairs}) == len(pairs)
l1, l2, l3, s1, s2, r, K = symbols('l1 l2 l3 s1 s2 r K', positive=True)
c, delta, a, b, d0, other = symbols('c delta a b d0 other', real=True)


def average(g):
    return sum(g(S(i), S(j)) for i, j in pairs)/len(pairs)


def gauss_kl(m1, v1, m2, v2):
    return (log(v2/v1) + (v1+(m1-m2)**2)/v2 - 1)/2


# Any decoder mean c gives an average behavioral error of at least V/2.
center = average(lambda i, j: j)
V = average(lambda i, j: (j-center)**2)
assert expand(average(lambda i, j: (j-c)**2/2) - V/2 - (c-center)**2/2) == 0
# Divergences of the product (9) from encoders N(0,s1), N(delta,s2): least for equal encoders.
s = s1*s2/(s1+s2)
both = gauss_kl(s*delta/s2, s, 0, s1) + gauss_kl(s*delta/s2, s, delta, s2)
ratio = (s1+s2)/sqrt(s1*s2)
assert simplify(ratio**2 - 4 - (s1-s2)**2/(s1*s2)) == 0
assert simplify(expand_log(both-log(ratio)+S.Half-delta**2/(2*(s1+s2)), force=True)) == 0
least = log(2)-S.Half
assert simplify(both.subs({s2: s1, delta: 0})-least) == 0
# The best constant rate is the mean count.
spikes = average(lambda i, j: r-i*log(r)+log(factorial(i)))
count = average(lambda i, j: i)
assert solve(diff(spikes, r), r) == [count] and diff(spikes, r, 2).subs(r, count) > 0
best = spikes.subs(r, count)
# Lower bound of (8) for encoders that ignore their inputs.
collapsed = l1*(best+h+V/2+least) + l2*best + l3*(h+V/2)
# f(x) = g(y) = N(K y, 1), decoder mean z/K, constant rate; the product (9) has variance 1/2.
error = {w0: {simplify(integral((j-z/K)**2/2*normal(z-K*j, w0))) for _, j in pairs} for w0 in (S.Half, S.One)}
assert error == {S.Half: {1/(4*K**2)}, S.One: {1/(2*K**2)}}
separated = l1*(best+h+1/(4*K**2)+least) + l2*best + l3*(h+1/(2*K**2))
margin = limit(expand(collapsed-separated), K, oo)
assert simplify(margin-(l1+l3)*V/2) == 0


def score_loss(m0, a0, b0, dist):
    return -m0/(1+exp(a0*dist-b0)) - (1-m0)/(1+exp(-a0*dist+b0))


# With a = 0 and b - a d0 every encoder pair has the matching loss of the collapsed pair.
assert all(simplify(score_loss(m0, a, b, d0)-score_loss(m0, 0, b-a*d0, other)) == 0 for m0 in (0, 1))
print('V:', V, 'margin:', factor(margin))
print('OK')
