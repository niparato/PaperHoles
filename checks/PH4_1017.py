from sympy import (Matrix, Rational as R, S, symbols, sqrt, simplify, integrate,
                   diff, zeros, Abs, Integral)

print('Theorem 3.2 (p. 5), (21)-(22) p. 16, (27) p. 17, (33) p. 18')
t, s, x = symbols('t s x', real=True)
y = symbols('y', positive=True)
lo, hi = -1, 1
density = R(1, hi-lo)


def mean(expr):
    return integrate(density*expr, (t, lo, hi))


def z(r):
    return Matrix([2+r, 0, 0])


assert density > 0 and mean(1) == 1
K = 4
w = [S.Zero] + [R(1, K)]*K
assert K > 0 and min(w) >= 0 and sum(w[1:]) == sum(w) == 1
e2, e3 = Matrix([0, 1, 0]), Matrix([0, 0, 1])
u = [e2, e2, -e2, e3, -e3]
eps = [1, 1, -1, 1, -1]
h = 1-t**2/4
assert diff(h, t) == -t/2
ymin, ymax = h.subs(t, hi), h.subs(t, 0)
assert h.subs(t, lo) == ymin == R(3, 4) and ymax == 1
beta = R(1, 24)
g = sqrt((s-x)**2+y**2)
assert simplify(diff(g, s, 2)-y**2/g**3) == 0
max_sq = (hi-lo)**2 + ymax**2
assert max_sq == 5 and max_sq <= R(5, 2)**2
curvature = ymin**2/(max_sq*R(5, 2))
assert curvature == R(9, 200) and curvature > beta > 0
print('curvature >=', ymin**2, '/ (5 sqrt(5)) >=', curvature, '> beta =', beta)

m = [z(a*t)+h*v for a, v in zip(eps, u)]
assert m[0] == m[1] and z(0) == Matrix([2, 0, 0]) and lo <= 0 <= hi
f = [S.Zero]*(K+1)
assert sum(a*b for a, b in zip(w, f)) == 0
assert sum((a*v for a, v in zip(w, u)), zeros(3, 1)) == zeros(3, 1)
assert Matrix.hstack(u[1], u[3]).rank() == 2
lower = G = S.Zero
for k in range(K+1):
    v = u[k]
    assert v.dot(v) == 1 and v[0] == 0
    for r in (lo, hi):
        for height in (ymin, ymax):
            a, b, c = z(r)+height*v
            assert 1 <= a <= 3 and abs(b) <= 1 and abs(c) <= 1
    d = z(x)+y*v-z(s)
    assert simplify(d.dot(d)-g**2) == 0
    # Reflection or identity preserves the uniform law.
    assert sorted([eps[k]*lo, eps[k]*hi]) == [lo, hi] and abs(eps[k]) == 1
    proj = z(m[k][0]-2)
    assert m[k]-proj == h*v and v.dot(m[k]) == h
    lower += w[k]*v.dot(m[k])
    delta = m[k]-z(s)
    G += w[k]*(sqrt(delta.dot(delta))-f[k])
star = mean(lower)
assert star == R(11, 12)
assert simplify(G-G.subs(s, -s)) == 0
G0 = G.subs(s, 0)
assert simplify(G0**2-(1+t**2/4)**2) == 0
L = mean(1+t**2/4)  # even, strongly convex G has its minimum at zero
F = mean(sqrt(simplify(G0**2).expand().factor()))
assert F == L == R(13, 12)
E1, E2 = F-L, star-L
assert E1 == 0 and E2 == -R(1, 6)
W = mean(Abs(t))
left, right = W**2, 4*(E1+E2)/beta
assert W == R(1, 2) and left == R(1, 4) and right == -16
assert left > right and left-right == R(65, 4)
print('L* =', star, 'F = L =', L, 'E1 =', E1, 'E2 =', E2)
print('W =', W, '(8):', left, '>', right, 'excess', left-right)
Tstar = z(m[0][0]-2)
assert Tstar == z(t)
shared = G.subs(s, Tstar[0]-2)
assert simplify((2*shared-sqrt(4*t**2+h**2))**2-h**2) == 0
shared_cost = Integral(density*shared, (t, lo, hi)).evalf(16)
print('(27):', star, 'vs approximately', shared_cost, '>=', L)
assert star < L <= shared_cost
shift = Tstar-z(0)
bound = beta*mean(shift.dot(shift))/2
assert E2 < bound == R(1, 144)
print('(33):', E2, '<', bound)

# Repair: a separate minimizer for each modality, as in the first line of (19).
# The segment M_B is convex and the weight of index 0 is zero.
assert w[0] == 0
D = S.Zero
for k in range(1, K+1):
    near = m[k][0]-2
    assert near in (t, -t)  # z(near) lies in M_B
    delta = m[k]-z(s)
    assert simplify(delta.dot(delta)-(s-near)**2-h**2) == 0  # minimum h at s = near
    D += w[k]*(mean(h)-f[k])
E1, E2 = F-D, star-D
right = 4*(E1+E2)/beta
assert D == R(11, 12) and E1 == R(1, 6) and E2 == 0
assert left <= right == 16
print('repair with (19) p. 16: D =', D, 'E1 =', E1, 'E2 =', E2, '(8):', left, '<=', right)
print('OK')
