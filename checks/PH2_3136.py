from itertools import combinations
import sympy as sp

print('Theorem 3.4, Definition 3.1, Algorithm 1, Appendix B pp. 11-12')
t, x = sp.symbols('t x')
r = sp.Rational(1, 10)
A = sp.Matrix([[2, 1, 0], [1, 3, 1], [0, 1, 4]])
B = sp.Matrix([[1, r], [r, 1]])
c, s = (1-t**2)/(1+t**2), 2*t/(1+t**2)
Q = sp.Matrix([[c, 0, -s], [0, 1, 0], [s, 0, c]])
assert (Q.T*Q).applyfunc(sp.cancel) == sp.eye(3)
M = (Q*A*Q.T).applyfunc(sp.factor)
Sigma = sp.diag(M, B)
d = Sigma.rows
spec = sorted(sp.diag(A, B).eigenvals())
assert spec == [1-r, 1+r, 3-sp.sqrt(3), 3, 3+sp.sqrt(3)] and spec[0] > 0
print('spectrum', spec, 'condition', spec[-1]/spec[0])

# Certify strict positivity on 0 < t <= 1/100 by x = 1/t - 100.
def positive(expr):
    for p in sp.fraction(sp.cancel(expr.subs(t, 1/(100+x)))):
        poly = sp.Poly(p, x)
        assert poly.TC() > 0 and min(poly.all_coeffs()) >= 0, poly


# Squared correlations, with the Schur complement for a singleton control.
def pair_cov(i, j, k=None):
    V = Sigma.extract([i, j], [i, j])
    if k is not None:
        v = Sigma.extract([i, j], [k])
        V -= v*v.T/Sigma[k, k]
    return V


def rho2(i, j, k=None):
    V = pair_cov(i, j, k)
    return sp.factor(V[0, 1]**2/(V[0, 0]*V[1, 1]))


print('Checking V_12^2 - V_11 V_22/100 and marginal rho_13')
for i, j in combinations(range(3), 2):
    for k in (None, 3-i-j):
        z = rho2(i, j, k)
        print(i+1, j+1, 'given', None if k is None else k+1, 'squared at zero:', z.subs(t, 0))
        if (i, j, k) == (0, 2, None):
            assert z.subs(t, 0) == 0 and sp.cancel(M[0, 2]+2*c*s) == 0
            positive(z)
            positive(r**2-z)
        else:
            assert z.subs(t, 0) > r**2
            V = pair_cov(i, j, k)
            positive(V[0, 1]**2-r**2*V[0, 0]*V[1, 1])

for triangle in (False, True):
    parents = [[], [0, 2] if not triangle else [0], [0, 1] if triangle else [], [], [3]]
    order = [0, 1, 2, 3, 4] if triangle else [0, 2, 1, 3, 4]
    degree = max(len(pa)+sum(i in p for p in parents) for i, pa in enumerate(parents))
    assert degree == 2
    V = Sigma if triangle else Sigma.subs(t, 0)
    residual = sp.eye(d)
    tests = []
    for i, pa in enumerate(parents):
        if pa:
            coef = V.extract([i], pa)*V.extract(pa, pa).inv()
            for j, b in zip(pa, coef):
                assert order.index(j) < order.index(i)
                residual[i, j] = -b
                z = rho2(j, i, *set(pa).difference([j]))
                if not triangle:
                    z = z.subs(t, 0)
                if j != 3:
                    positive(z-r**2)
                tests.append(z)
    noise = (residual*V*residual.T).applyfunc(sp.cancel)
    assert noise.is_diagonal()  # positive definite by invertible congruence
    assert tests[-1] == r**2
    F = 1/tests[-1]
    print('triangle', triangle, 'degree', degree, 'minimum', sp.sqrt(tests[-1]), 'F', F)
    assert F == 100

D = sp.factor(((A.inv()*M).trace()-3)/2)  # equal determinants, B cancels
assert sp.cancel(D-2*t**2*(3*t**2+2*t+9)/(9*(1+t**2)**2)) == 0
positive(3*t**2-D)
delta = sp.Rational(1, 4)
print('d/delta', d/delta, 'KL', D)
# n = 1/(100t) ranges over all reals >= 1, hence covers every integer sample size.
n = 1/(100*t)
tv_bound = sp.Rational(1, 4)
positive(tv_bound**2-n*D/2)
assert 1-tv_bound > 2*delta
print('t = 1/(100n), TV <', tv_bound, 'error sum >', 1-tv_bound, 'claimed <=', 2*delta)
print('OK')
