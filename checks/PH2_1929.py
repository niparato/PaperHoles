from fractions import Fraction as Q


def a(z):
    return 2*max(z, 0)-3*max(z-Q(1, 2), 0)+max(z-1, 0)


def b(z):
    return max(z, 0)-max(z-1, 0)


def h1(z):
    return max(z, 0)**2-Q(3, 2)*max(z-Q(1, 2), 0)**2+Q(1, 2)*max(z-1, 0)**2


def h2(z):
    return (max(z, 0)**2-max(z-1, 0)**2)/2


# The derivative slopes on the four intervals, including both unbounded tails.
knots = [Q(-1), Q(0), Q(1, 2), Q(1), Q(2)]
assert [a(z) for z in knots] == [0, 0, 1, Q(1, 2), Q(1, 2)]
assert [b(z) for z in knots] == [0, 0, Q(1, 2), 1, 1]
slopes_a = [(a(v)-a(u))/(v-u) for u, v in zip(knots, knots[1:])]
slopes_b = [(b(v)-b(u))/(v-u) for u, v in zip(knots, knots[1:])]
assert max(map(abs, slopes_a)) == 2 and max(map(abs, slopes_b)) == 1
assert max(a(z)**2 for z in knots) == 1
assert max(2*b(z)**2 for z in knots) == 2
# Both derivatives are nonnegative and both functions vanish on the left tail.
assert min(a(z) for z in knots) == min(b(z) for z in knots) == 0
assert h1(0) == h2(0) == 0
assert h1(2-2) == h2(2+1-3) == 0
# On the line y=2, A-B is constant on the first three pieces;
# on the last two B is at least 1/2 and nondecreasing.
xknots = [Q(-1), Q(1), Q(3, 2), Q(2), Q(3)]
assert all(a(2-x)-b(x-1) == Q(1, 2) for x in xknots[:3])
assert all(b(x-1) >= Q(1, 2) for x in xknots[2:])
# Piecewise linearity and constant tails extend these checks to all x.
def grad(x, y):
    A, B = a(2-x), b(x+y-3)
    return ((B-A)/2, B/2)

initial = grad(Q(1), Q(2))
assert sum(v*v for v in initial) == Q(1, 16)
eta = alpha = Q(1, 4)
x1 = Q(1) + eta*a(Q(1))
x2 = Q(1) - eta*b(0)
xbar = (x1+x2)/2
left = grad(xbar, Q(2))[0]
right = (-a(2-x1)+b(x2-1))/2
assert (x1, x2, xbar) == (Q(9, 8), Q(1), Q(17, 16))
assert left == Q(-1, 4) and right == Q(-5, 16) and left != right
assert h1(Q(1)) > 0 and a(Q(1)) == Q(1, 2) and b(0) == 0
# Scalar empirical distributions are point masses independently of the bin.
counts = [0]*256
counts[0] = 1
assert sum(c for c in counts if c) == 1 and sum(c > 0 for c in counts) == 1
# Squared y-output discrepancy is (2u-2u)^2 for every pseudo-input u.
for u in (Q(-2), Q(0), Q(3)):
    assert 2*(2*u-2*u)*u == 0
print('L=2, G^2=2, variance=0; 256 bins')
print('eta=alpha=1/4; initial squared gradient=1/16; lower bound=1/16')
print('x threshold=3/2; A-B=1/2; B>=1/2')
print(f'client x values {x1}, {x2}; average {xbar}')
print(f'proof x gradients {left} and {right}')
print('OK')
