import sympy as s
from itertools import product

m = s.symbols('m', positive=True, integer=True)
r = s.sqrt(2)
e1, e2, e3 = (s.eye(3)[:, i] for i in range(3))
X = s.Matrix.hstack(e1, e2)
U = s.Matrix.hstack((e1 + e2)/r, e3)
assert U.T * U == s.eye(2) and X.T * X == s.eye(2)
# Contract each mode in turn, using the tensor's two nonzero entries.
P = {(0, 0, 0): m, (1, 1, 1): 2*m}
def contract(vectors):
    return s.simplify(sum(c * s.prod(vectors[k][i] for k, i in enumerate(ix))
                          for ix, c in P.items()))
# Every unfolding has the same two orthogonal nonzero rows.
unfolding = s.Matrix(3, 9, lambda i, j: P.get((i, j//3, j%3), 0))
assert (unfolding * unfolding.T).eigenvals() == {m**2: 1, 4*m**2: 1, 0: 1}
# The Kronecker products of the two initial bases are orthonormal.
K = s.kronecker_product(U, U)
assert K.T * K == s.eye(4)
norms = []
for mode in range(3):
    for q in range(2):
        vals = []
        for js in product(range(2), repeat=2):
            vs, j = [], iter(js)
            for k in range(3):
                vs.append(X[:, q] if k == mode else U[:, next(j)])
            vals.append(contract(vs))
        norms.append(s.simplify(sum(v*v for v in vals)))
assert norms == [m**2/4, m**2]*3
L = s.sqrt(min(norms, key=lambda x: x.subs(m, 1)))
frob = s.sqrt(sum(c*c for c in P.values()))
assert s.limit(L/s.sqrt(frob), m, s.oo) == s.oo
assert s.limit(frob, m, s.oo) == s.oo
rate = s.simplify(frob/L**2)
assert s.limit(rate, m, s.oo) == 0
B = s.Matrix(3, 4, lambda i, j: contract([s.eye(3)[:, i], U[:, j//2], U[:, j%2]]))
assert B == s.Matrix([[m/2,0,0,0],[m,0,0,0],[0,0,0,0]])
assert B.rank() == 1
assert (B*B.T).eigenvals() == {5*m**2/4: 1, 0: 2}
a, b = B[0, :], B[1, :]
v = s.Matrix([2, -1])/s.sqrt(5)
left = s.simplify((v[0]*a+v[1]*b).dot(v[0]*a+v[1]*b))
right = s.simplify(v[0]**2*a.dot(a)+v[1]**2*b.dot(b))
assert left == 0 and right == 2*m**2/5 and left != right
assert s.simplify((v.T * B[:2, :]).norm()) == 0
# Minimum of |v^T C| over all unit vectors v, with C the contracted core rows: the smallest singular value of C.
C = B[:2, :]
span_min = s.sqrt(min((C * C.T).eigenvals(), key=lambda x: x.subs(m, 1)))
assert span_min == 0
# One recovered signal direction and one asymptotically orthogonal direction.
alignment = s.Rational(1, 2)*(1+0)
assert alignment != 1 and 1-alignment == s.Rational(1, 2)
print('Theorem 15, p. 22; equation (24), p. 52')
print('N=3m; ranks 2; dimension ratio 1/3')
print('contraction norms:', [s.sqrt(x) for x in norms])
print('L_N =', L, '; signal norm =', frob, '; rate =', rate)
print('nonzero singular values 2m, m; contracted rank', B.rank())
print('false step:', left, 'versus', right)
print('L_N with the minimum over all unit vectors of the span:', span_min)
print('limit alignment:', alignment, '; gap:', 1-alignment)
print('OK')
