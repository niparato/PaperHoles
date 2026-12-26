from itertools import product
from sympy import Matrix, Rational, gamma, integrate, pi, sqrt, symbols

s, p = 1, 2
E = tuple(product((0, 1), repeat=s))
d = Matrix(len(E), len(E), lambda i, j: sum(a != b for a, b in zip(E[i], E[j])))
assert E == ((0,), (1,)) and p >= 1
for i, j, k in product(range(len(E)), repeat=3):
    assert (d[i, j] == 0) == (i == j)
    assert 0 <= d[i, j] == d[j, i] <= 1
    assert d[i, j] <= d[i, k] + d[k, j]

U = Matrix([Rational(1, len(E)) for x in E])
P, Q = Matrix([1, 0]), U
w = Rational(1, 2)
assert 0 <= w <= 1
R = w*P + (1-w)*Q
assert R == Matrix([Rational(3, 4), Rational(1, 4)])
ones = Matrix([1, 1])


def cost(plan):
    return sum(plan[i, j]*d[i, j]**p for i, j in product(range(2), repeat=2))


def optimal(mu):
    assert min(mu) >= 0 and sum(mu) == 1
    # Identity centering. The (0,0) entry t determines all other entries.
    def plan(t):
        return Matrix([[t, mu[0]-t], [U[0]-t, mu[1]-U[0]+t]])

    lo, hi = max(0, U[0]-mu[1]), min(mu[0], U[0])
    assert lo <= hi
    ends = [plan(lo), plan(hi)]
    for a in ends:
        assert min(a) >= 0 and a*ones == mu and a.T*ones == U
    best = min(ends, key=cost)  # linear cost on the feasible interval
    assert cost(best) == abs(mu[1]-U[1])
    return best


A, B, C = map(optimal, (P, Q, R))
gp, gq, gr = [cost(a)**Rational(1, p) for a in (A, B, C)]
assert (gp, gq, gr) == (1/sqrt(2), 0, Rational(1, 2))
rhs = w*gp + (1-w)*gq
assert gr > rhs and gr-rhs == (2-sqrt(2))/4
mixed = w*A + (1-w)*B
assert mixed*ones == R and mixed.T*ones == U
assert cost(mixed) == w*cost(A) + (1-w)*cost(B) == gr**p
assert sqrt(cost(mixed)) == gr > rhs == 1/(2*sqrt(2))
print('R:', list(R), 'costs:', *map(cost, (A, B, C)))
print('G2(P), G2(Q), G2(R):', gp, gq, gr)
print('p. 19, (26) > (27):', sqrt(cost(mixed)), '>', rhs, 'gap:', gr-rhs)

# Attribution: each atom translated by its own mean is zero.
n = 8
e = Matrix.eye(n).col(0)
zero = Matrix.zeros(n, 1)
atoms = (-e, e)
mean = sum(atoms, zero)/len(atoms)
assert mean == zero and all((x-mean).norm() == 1 for x in atoms)
z = Matrix(symbols('x:8'))
assert z-z == zero
r, t = symbols('r t', nonnegative=True)
cdf = r**n  # volume ratio of concentric balls
pdf = cdf.diff(r)
assert integrate(pdf, (r, 0, 1)) == 1
one, two = [integrate(r**p*pdf, (r, 0, 1)) for p in (1, 2)]
assert (one, two) == (Rational(8, 9), Rational(4, 5))


def volume(dim):
    half = Rational(dim, 2)
    return pi**half/gamma(1+half)


slice_density = volume(n-1)/volume(n)*(1-t**2)**Rational(n-1, 2)
assert integrate(slice_density, (t, 0, 1)) == w
a = 2*integrate(t*slice_density, (t, 0, 1))
assert a == 256/(315*pi)
# Reflect to Y_1 = t >= 0 and rotate the other coordinates to length v.
v = symbols('v', nonnegative=True)
y = Matrix([t, v] + [0]*(n-2))
far, near = [(x-y).dot(x-y).expand() for x in atoms]
assert (far-near).expand() == 4*t
assert near == ((1-t)**2+v**2).expand()
v2 = (n-1)*two/n
assert v2 == Rational(7, 10)
squared = near.xreplace({t**2: two/n, v**2: v2, t: a})
assert squared == Rational(9, 5)-512/(315*pi) > two
atom_average = sum(sqrt(two) for x in atoms)/len(atoms)
assert sqrt(squared) > atom_average
lower = sqrt((1-a)**2 + v2**2)
assert lower > 1 > one
print('p. 17: E|Y1|, E V^2:', a, v2)
print('G2 squared:', squared, '>', two, '; G2:', sqrt(squared), '>', atom_average)
print('G1 lower bound:', lower, '> 1 >', one)
print('OK')
