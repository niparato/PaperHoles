from sympy import Matrix, Rational, diag, eye, factorial, ones, sin, sqrt, trace

print('Theorem 3 p. 18; (22) p. 16; (28)-(30) p. 19; Step 6 p. 21')
I = eye(2)
U = ones(2)
M = Matrix([[0, 1], [1, 0]])
A = M  # adjacency of K2
assert A == A.T and A.trace() == 0 and A[0, 1] == 1
deg = diag(*[sum(A.row(i)) for i in range(2)])
assert deg == I
L = I - deg**(-Rational(1, 2)) * A * deg**(-Rational(1, 2))
V = Matrix([[1, 1], [1, -1]]) / sqrt(2)
assert V.T * V == I and V.T * L * V == diag(0, 2)
D = L
assert U*M == U and D*M == -D and L*U == 0*U and L*D == 2*D

# Haar scaling functions at lambda/2, with the continuous value at zero.
def haar(lam):
    x = Rational(lam, 4)
    low = sin(x)/x if x else 1
    return low, sqrt(1-low**2)

low0, high0 = haar(0)
a, b = haar(2)
assert (low0, high0) == (1, 0) and (a*a + b*b).expand() == 1
W0 = V * diag(low0, a) * V.T
W1 = V * diag(high0, b) * V.T
assert (W0.T*W0 + W1.T*W1).expand() == I
q = a*(1+b)
# Alternating sine series through degrees 3 and 5.
x = Rational(1, 2)
lo = 2*(x-x**3/factorial(3))
hi = lo + 2*x**5/factorial(5)
assert 0 < lo < hi < 1 and 1-hi**2 > Rational(1, 4)**2
assert 1 < lo*(1+Rational(1, 4)) < 2*hi < 2

X = U + D/2
P = I
theta = M/q
assert P.T*P == I and M.T*M == I and all(v >= 0 for v in M)
assert (theta.T*theta - I/q**2).applyfunc(lambda v: v.cancel()) == 0*I
pre = (P*(W0*X*theta + W0*W1*X*theta)).applyfunc(lambda v: v.cancel())
assert (pre - (U/q - D/2)).applyfunc(lambda v: v.cancel()) == 0*I
assert all(v > 0 for v in pre)
Z = pre.applyfunc(lambda v: max(0, v))
out = X + Z
assert (out - (1+1/q)*U).applyfunc(lambda v: v.cancel()) == 0*I


def energy(Y):
    return trace(Y.T*L*Y).cancel()


before, branch, after = map(energy, (X, Z, out))
cross = (2*trace(X.T*L*Z)).cancel()
assert before == branch == 2 and cross == -4 < 0
assert after == before + branch + cross == 0 and before-after == 2
assert after < before
for name, value in [('a', a), ('b', b), ('q', q), ('C', 1/q), ('minimum', min(pre))]:
    print(f'{name} = {value.evalf():.6f}')
print('input, branch, cross term, output:', before, branch, cross, after)
print('OK')
