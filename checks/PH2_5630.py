from fractions import Fraction as R
from math import comb, isqrt, log

C = ((R(4, 5), R(3, 10)), (R(1, 5), R(7, 10)))
counts = (100, 1)
n = sum(counts)
hist = tuple(R(k, n) for k in counts)
p = R(1, 10)
q = (p, 1-p)
source = (R(1, 2), R(1, 2))
tau = weight = 1
L = ((weight, -weight), (-weight, weight))


def mv(A, x):
    return tuple(sum(a*b for a, b in zip(row, x)) for row in A)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def det(A):
    return A[0][0]*A[1][1] - A[1][0]*A[0][1]


r = mv(C, q)
for dist in (source, q, *zip(*C), hist, r):
    assert min(dist) > 0 and sum(dist) == 1
assert source != q and det(C) == R(1, 2)
assert min(counts) > 0 and comb(n, counts[0])*r[0]**counts[0]*r[1]**counts[1] > 0
assert tau > 0 and 0 < weight <= 1
F0 = tuple(tuple((x if i == j else 0)-x*y for j, y in enumerate(r))
           for i, x in enumerate(r))
# Both symmetric matrices have zero row sums, so the other eigenvalue is the trace.
for A in (L, F0):
    assert A[0][1] == A[1][0] and mv(A, (1, 1)) == (0, 0) and A[0][0] > 0
lam = L[0][0]+L[1][1]
assert lam == 2
print('C, determinant, counts, n, histogram:', C, det(C), counts, n, hist)
for row in C:
    print(*row)
# p = sin^2(t/2) on (0, pi): p' = sqrt(p(1-p)), p'' = (1-2p)/2.
speed2 = p*(1-p)
dp = R(isqrt(speed2.numerator), isqrt(speed2.denominator))
assert dp > 0 and dp**2 == p*(1-p)
ddp = (1-2*p)/2
v = (dp, -dp)
a = (ddp, -ddp)
g = sum(x*x/y for x, y in zip(v, q))
assert sum(v) == sum(a) == 0 and g == 1
dr, ddr = mv(C, v), mv(C, a)
print('p, derivatives, predicted probability and derivatives:', p, dp, ddp, r[0], dr[0], ddr[0])
terms = tuple((d/x)**2-b/x for x, d, b in zip(r, dr, ddr))
lik = dot(hist, terms)
assert terms == (-R(19, 49), R(61, 169))
print('likelihood coefficients:', *terms)
rhs20 = dot(v, mv(F0, v))
assert lik == -R(318111, 836381) < 0 < rhs20 == R(819, 10000)
print('Eq. (20), p. 18:', lik, float(lik), rhs20)
# Centered log probabilities, in units of log(9), and their derivatives.
base = q[1]/q[0]
assert base == 9
theta = (-R(1, 2), R(1, 2))
dlogs = tuple(d/x for d, x in zip(v, q))
ddlogs = tuple(b/x-d*d for b, x, d in zip(a, q, dlogs))
dz, ddz = (x-y for x, y in (dlogs, ddlogs))
assert dz == R(10, 3) and dz**2 == R(100, 9) and -ddz == R(40, 9)
reg = tau*weight*(dz**2-ddz*log(base))
curvature = n*lik + reg
lambda_min = sum(F0[0])  # eigenvalue on the all-ones vector
bound = (n*lambda_min + tau*lam)*g
assert curvature < 0 < bound and log(base) < 3 and n*lik + tau*weight*(dz**2-3*ddz) < 0
print('z derivatives, square, log coefficient:', dz, ddz, dz**2, -ddz)
print(f'F second derivative {curvature:.8f}, bound {bound}, gap {bound-curvature:.8f}')
# Eq. (32): the likelihood part has zero sum; compare the two graph terms.
score = tuple(n*(1-h/x) for h, x in zip(hist, r))
fit = tuple(x*y for x, y in zip(q, mv(zip(*C), score)))
assert sum(fit) == 0
correct = tuple(tau*x for x in mv(L, theta))
claimed = tuple(x*y for x, y in zip(q, correct))
assert sum(correct) == 0 and sum(claimed) == R(4, 5)
print('Eq. (32), p. 20, graph sums in units of log', base, ':', sum(correct), sum(claimed))

# Three classes: factor sqrt(scale) out of a and all first derivatives.
masses = (32, 1, 223)
q = tuple(R(x, sum(masses)) for x in masses)
counts = (98, 1, 1)
n = sum(counts)
source = (R(1, 3),)*3
base, delta = R(7, 24), R(1, 8)
C = tuple(tuple(base + delta*(i == j) for j in range(3)) for i in range(3))
r = mv(C, q)
for dist in (source, q, *zip(*C), r, tuple(R(k, n) for k in counts)):
    assert min(dist) > 0 and sum(dist) == 1
assert source != q and min(counts) > 0
# C acts by delta on the zero-sum plane and by 1 on constants.
assert delta > 0 and 3*base + delta == 1
b = (1, 0, -q[0]/q[2])
scale = 1/dot(q, tuple(x*x for x in b))
assert dot(q, b) == 0 and scale == R(1784, 255)
v = tuple(x*y for x, y in zip(q, b))
a = tuple(x*(scale*y*y-1)/2 for x, y in zip(q, b))
assert sum(v) == sum(a) == 0 and scale*sum(d*d/x for d, x in zip(v, q)) == 1
dr, ddr = mv(C, v), mv(C, a)
lik = dot(counts, tuple(scale*(d/x)**2-h/x for x, d, h in zip(r, dr, ddr)))
# Unit edges 1-2 and 3-2; centering cancels in log differences.
ddlogs = tuple(h/x-scale*y*y for h, x, y in zip(a, q, b))
reg = sum(scale*(b[i]-b[1])**2 + log(q[i]/q[1])*(ddlogs[i]-ddlogs[1])
          for i in (0, 2))
assert lik == -R(493439069447498, 37843535533795) < 0
assert reg < 0 and all(log(q[i]/q[1]) > 2 for i in (0, 2))
print('masses, total, C coefficients, counts, scale, direction:', *masses, sum(masses), base, delta, counts, scale, *b)
print(f'Likelihood and unit-weight penalty curvatures: {float(lik):.8f}, {reg:.8f}')
print('OK')
