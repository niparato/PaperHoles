from fractions import Fraction as Q
from itertools import combinations


def scale(a, u):
    return tuple(a * v for v in u)


def d2(p, x):
    return sum((a - b)**2 for a, b in zip(p, x))


def check(s):
    k = r = 1
    eps = Q(1, 4)
    assert s >= 2 and k > 0 and r >= 0 and 0 < eps < 1
    rho = Q(1, 10000 * s**2)
    h = rho**2
    delta = 32 * h
    R = 1 - rho + delta
    assert Q(1, 2) < R < 1 and R**2 + h**2 < 1
    o = (0, 0, 0)
    e = (0, 0, 1)
    u = []
    for i in range(s):
        t = Q(i, s)
        u.append(scale(1 / (1 + t*t), (1 - t*t, 2*t, 0)))
    assert all(d2(v, o) == 1 for v in u)
    a = min(d2(v, w) for v, w in combinations(u, 2))
    assert a >= Q(1, s*s) and 0 < rho < min(Q(1, 10000), a/1000)
    p = [scale(R, v) for v in u]
    x = [scale(-rho, v) for v in u]
    b = [scale(sign*(1+h), e) for sign in (-1, 1)]
    y = [scale(sign*h, e) for sign in (-1, 1)]
    P, F = p+b, [o]+x+y
    n = len(P)
    assert len(set(P)) == s+2 and len(set(F)) == s+3 and k <= len(F)
    assert all(len(v) == 3 for v in P+F)

    # Compare squared distances to squared thresholds; no rounded roots.
    opt = 2*h
    assert d2(*b) == (2*r + opt)**2
    assert all(d2(v, o) == R**2 for v in p)
    assert all(d2(v, o) == (r + opt/2)**2 for v in b)
    for i, q in enumerate(y):
        assert [v for v in P if d2(v, q) > r*r] == [b[1-i]]
        assert d2(b[1-i], q) == (r + opt)**2
    lo, hi = (1-eps)*opt/opt, (1+eps)*opt/opt
    assert 0 < lo <= 1 <= hi < 2
    for i, q in enumerate(x):
        assert d2(p[i], q) == (r+delta)**2
        for j, v in enumerate(p):
            if j != i:
                z = d2(v, q)
                assert z == (1+delta)**2 - R*rho*d2(u[i], u[j])
                assert z <= 1 + 3*delta - R*rho/s**2 < r*r
        for v in b:
            assert r*r < d2(v, q) == (1+h)**2+h < (r+2*h)**2
    upper = len(b)*hi*2*h
    lower = (1-eps)*delta
    assert upper < lower
    assert {v for q in x for v in p if d2(v, q) > r*r} | set(b) == set(P)

    alpha = 36
    assert opt <= alpha*opt
    D = s*R + 2*(1+h)
    G = D/(alpha*n)
    assert all(d2(v, o) > G**2 for v in P)
    outer = eps*D/(2*alpha)
    assert outer == D/288 > opt/2 == h > eps*opt/2 == h/4
    print('outer divisor:', D/outer)
    print('s, n, rho, optimum:', s, n, rho, opt)
    print('weights:', lo, hi, 'delta, upper, lower in rho^2:', delta/h, upper/h, lower/h)
    print('p. 16: alpha, D, G, outer term, half optimum, target:',
          alpha, D, G, outer, opt/2, eps*opt/2)
    print('rho denominator factor:', 1/rho/s**2)


for size in (2, 5, 16, 64):
    check(size)
print('OK')
