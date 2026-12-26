from sympy import Matrix, Rational as Q, ceiling, degree, expand, symbols, zeros

print('Theorems 3.1, 3.2; Assumptions 2.1, 2.2; (10), (12), (13), (14), (16), (17), (18); pp. 18, 21')
h, a, b, t = symbols('theta A B t', real=True)
r, R, eps = Q(1, 4) - h**2, h**2, Q(1, 4)
assert eps > 0 and R.is_nonnegative
d = max(ceiling(degree(p, h)/2) for p in (r, R))
assert d == 1
lo, hi = -Q(1, 2), Q(1, 2)
assert expand(r - (h-lo)*(hi-h)) == 0 and 1+lo > 0
weights = {Q(1, 2): Q(5, 8), Q(3, 2): Q(3, 8)}
assert sum(weights.values()) == 1 and min(weights.values()) > 0
bound = max(max(weights), 1+hi)
assert 1/bound == Q(2, 3)
mu = {s*u: w/2 for u, w in weights.items() for s in (-1, 1)}


def component(k):
    return expand(((1+h)**k + (-1-h)**k)/2)


for k in range(5):
    p = component(k)
    assert degree(p, h) <= k and p == (0 if k % 2 else expand((1+h)**k))


# Order-one blocks in the bases (1,theta), (1,x,y), (1,x).
phi = Matrix([h**k for k in range(3)]).subs(h, 0)
M = Matrix(2, 2, lambda i, j: phi[i+j])
local = r.subs(h, 0)
assert M.is_positive_semidefinite and local == Q(1, 4)
assert M.rank() == M[:1, :1].rank() == 1
m = Matrix([sum(w*x**k for x, w in mu.items()) for k in range(3)])
n = Matrix([component(k).subs(h, 0) for k in range(3)])
assert m == n == Matrix([1, 0, 1])
L = zeros(3)
for s in (-1, 1):
    v = Matrix([1, s, s])
    L += v*v.T/2
assert L.is_positive_semidefinite
for i, marginal in [(1, m), (2, n)]:
    assert Matrix([L[0, 0], L[0, i], L[i, i]]) == marginal
plus = minus = zeros(3, 1)
assert plus-minus == m-n
for seq in (plus, minus, m-plus, n-minus):
    assert Matrix(2, 2, lambda i, j: seq[i+j]).is_positive_semidefinite
cost = Matrix([0, 1, -1])
w_sdp = cost.dot(L*cost) + eps*M[1, 1]
tv_sdp = plus[0]+minus[0] + eps*M[1, 1]
assert w_sdp == tv_sdp == 0
print('moments', m.T, 'rank', M.rank(), 'localizer', local, 'SDPs', w_sdp, tv_sdp)

# Same signs minimize squared cost at each pair of positive radii.
f = (a-b)**2 + eps*R.subs(h, b-1)
opt = (4*a+1)/5
lower = (a-1)**2/5
assert expand(f-lower-Q(5, 4)*(b-opt)**2) == 0
radii = [opt.subs(a, u) for u in weights]
assert radii == [Q(3, 5), Q(7, 5)] and len(set(radii)) > M.rank()
assert all(lo <= v-1 <= hi for v in radii)
w_true = sum(w*f.subs({a: u, b: opt.subs(a, u)}) for u, w in weights.items())
assert all(lower.subs(a, u) == w_true for u in weights)
assert w_true == Q(1, 20) > w_sdp


def mix(radial):
    assert all(lo <= u-1 <= hi for u in radial)
    return {s*u: w/2 for u, w in radial.items() for s in (-1, 1)}


def tv_value(radial):
    nu = mix(radial)
    norm = sum(abs(mu.get(x, 0)-nu.get(x, 0)) for x in mu.keys() | nu.keys())
    return norm + eps*sum(w*R.subs(h, u-1) for u, w in radial.items())


assert mix(weights) == mu and len(weights) > M.rank()
tv_true = tv_value(weights)
assert all(eps*R.subs(h, u-1) == tv_true for u in weights)
tv_bound = 2*t + (1-t)*tv_true
assert tv_bound.diff(t) > 0 and tv_bound.subs(t, 0) == tv_true == Q(1, 16) > tv_sdp
w_flat = sum(w*f.subs({a: u, b: 1}) for u, w in weights.items())
tv_flat = tv_value({1: Q(1)})
assert w_flat == Q(1, 4) > w_true and tv_flat == 2 > tv_true
print('optimal radii', radii, 'true values', w_true, tv_true, 'extracted values', w_flat, tv_flat)
print('OK')
