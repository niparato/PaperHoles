from itertools import product
from sympy import Rational as Q, symbols, exp, oo, limit, expand, simplify

n = symbols('n', positive=True, integer=True)
c1, c2 = symbols('c1 c2', positive=True)
D = ((0, Q(1, 32)), (Q(31, 32), 1))
m, p, pp, ppp = 3, 4, 4, 4
y = Q(1, 8)
beta = (n**-2, n**-2, 1)
assert p >= 2 and pp > 2 and ppp > 2 and y > 0
assert all(b > 0 for b in beta)


def mean(xs):
    xs = list(xs)
    return sum(xs) * Q(1, len(xs))


def loss(meta, task, z):
    return z  # the only model is returned for every input


Z = sum(D, ())
assert min(Z) >= 0
for a, b, z, w in product(Z, repeat=4):
    base = loss(a, a, z)
    assert abs(base - loss(b, a, z)) <= beta[0]
    assert abs(base - loss(a, b, z)) <= beta[1]
    assert abs(base - loss(a, a, w)) <= beta[2]


def moment(i, q):
    return mean(mean((beta[i] * 1)**q for z, w in product(d, repeat=2)) for d in D)


assert all(moment(i, q).is_finite for i, q in enumerate((p, pp, ppp)))
shift = moment(0, 1) + moment(1, 1)
pop = mean(mean(loss(None, None, z) for z in d) for d in D)
print('Theorem 3.14, p. 8; Assumption 3.12 (9)-(11); Theorem 2.2, p. 3; (104)-(105), p. 27')
print('D:', D, 'm, p, y:', m, p, y, 'population:', pop, 'shift:', shift)
# For fixed types, all endpoints are attainable by taking each sample at its endpoint.
intervals = []
for types in product(range(len(D)), repeat=m):
    lo, hi = [mean(f(D[t]) for t in types) - pop for f in (min, max)]
    intervals.append((lo, hi))
    if sum(types) >= 2:
        assert lo >= Q(7, 48)
    else:
        assert hi <= -Q(7, 48)
print('gap ranges:', intervals)
threshold = y + shift
start = 10
assert threshold.subs(n, start) < Q(7, 48) and threshold.diff(n) < 0
print('n >=', start, 'maximum threshold:', threshold.subs(n, start))
prob = mean(1 if lo >= Q(7, 48) else 0 for lo, hi in intervals)
assert prob == Q(1, 2)
print('event probability:', prob)


def B(q):
    return expand(m*n*moment(0, q) + n*Q(1, m**(q-1))*moment(1, q)
                  + (m*n)**(1-q)*moment(2, q))


assert B(p) == Q(82, 27)/n**7 + 1/(27*n**3)
assert B(2) == Q(10, 3)/n**3 + 1/(3*n)
print('B4, B2:', B(p), B(2))
for d in D:
    assert all((z > Q(1, 2)) == (d == D[1]) for z in d)
high = mean(mean(1 if z > Q(1, 2) else 0 for z in d) for d in D)
joint = mean(mean(1 if min(z, w) > Q(1, 2) else 0 for z, w in product(d, repeat=2)) for d in D)
print('joint vs product:', joint, high**2)
assert joint == Q(1, 2) > high**2 == Q(1, 4)
a = 2*beta[0] + beta[1]/m + beta[2]/(m*n)
print('replacement bound:', a)
for label, fourth, second in [('3.14', B(p), B(2)), ('(105)', m*n*a**p, m*n*a**2)]:
    rhs = c1*fourth/y**p + 2*exp(-c2*y**2/second)
    end = limit(rhs, n, oo)
    print(label, 'RHS:', rhs, 'limit:', end, 'limiting excess:', prob-end)
    assert end == 0 and prob > end


# One continuous task law. The loss is the largest share of the task dataset
# that occurs in one training dataset; hits() is n times this loss.
def hits(metas, task):
    return max(len(set(task) & set(s)) for s in metas)


size, points = 2, range(4)
for s, t, u in product(product(points, repeat=size), repeat=3):
    for i, v in product(range(size), points):
        s2, u2 = s[:i] + (v,) + s[i+1:], u[:i] + (v,) + u[i+1:]
        assert abs(hits((s, t), u) - hits((s2, t), u)) <= 1  # (9) with beta = 1/n
        assert abs(hits((s, t), u) - hits((s, t), u2)) <= 1  # (10) with beta' = 1/n
# Draws from a continuous law are distinct almost surely.
train, fresh = [(0, 1), (2, 3), (4, 5)], (6, 7)
gap = mean(Q(hits(train, s) - hits(train, fresh), size) for s in train)
assert gap == 1 and gap >= Q(1, 2) + Q(2, 4)
k, a, b, c = symbols('m a b c', positive=True)


def B_const(q, e9, e10, e11):  # B_q for m = k tasks and constant bounds in (9)-(11)
    return k*n*e9**q + n*k**(1-q)*e10**q + (k*n)**(1-q)*e11**q


assert all(limit(B_const(q, 1/n, 1/n, 0), n, oo) == 0 for q in (p, 2))
print('one law: gap', gap, 'B4, B2:', *(expand(B_const(q, 1/n, 1/n, 0)) for q in (p, 2)))
# Whole datasets as the m independent variables: n single exchanges per dataset.
for q in (p, 2):
    whole = k*n**q*(a**q + (b/k)**q + (c/(k*n))**q)
    assert simplify(whole - n**(q-1)*B_const(q, a, b, c)) == 0
print('whole datasets: factor n^(q-1) on B_q for q =', p, 2)
print('OK')
