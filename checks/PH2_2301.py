"""Theorem 3.6 (p. 5) of "Learning General Causal Structures with Hidden Dynamic Process for Climate Analysis"
(ICML 2026, PMLR 306): two models of the form (1) with the same latents and the same observations at every point,
but with opposite edges between the two observed variables.  Everything is exact."""
from fractions import Fraction
from itertools import combinations

import sympy as sp

z1, z2, s1, s2, x1, x2, e1, e2 = sp.symbols("z1 z2 s1 s2 x1 x2 e1 e2", real=True)
Z, S, X, E = (z1, z2), (s1, s2), (x1, x2), (e1, e2)
mu1, mu2, w1, w2 = z1 + 3 * z2, 2 * z1 + z2, 1 + z1**2, 1 + z2**2
half, root2 = sp.Rational(1, 2), sp.sqrt(2)
AR = (Fraction(1, 2), Fraction(1, 3))  # z_{t,j} = AR[j] z_{t-1,j} + N(0, 1), stationary

# Eq. (1), p. 2: x_i = g_i(x, z, s_i) in causal order, s_i = g_{s_i}(z, eps_i); the estimated latents are hat z = z
TRUE = dict(g=(w1 * s1, x1 + w2 * s2), order=(0, 1), s=((mu1 + e1) / w1, (mu2 + e2) / w2))
EST = dict(g=(x2 / 2 + w1 * s1, w2 * s2), order=(1, 0),
           s=((mu1 - mu2 + root2 * e1) / (2 * w1), (mu1 + mu2 + root2 * e2) / w2))


def mixing(model):
    """x = m(z, s): insert the structural equations along the causal order."""
    x = {}
    for i in model["order"]:
        x[X[i]] = model["g"][i].subs(x)
    return sp.Matrix([x[x1], x[x2]])


def same(a, b):
    return sp.simplify(sp.Matrix(a) - sp.Matrix(b)).is_zero_matrix


def graph(model):
    """J_g = (d g_i / d x_j); Corollary 2 (p. 5) must give the same matrix, I - D_m J_m^-1."""
    J, Jm = sp.Matrix(2, 2, lambda i, j: sp.diff(model["g"][i], X[j])), mixing(model).jacobian(S)
    assert same(sp.eye(2) - sp.diag(Jm[0, 0], Jm[1, 1]) * Jm.inv(), J)
    return J


# ---- the same observations: the noises of the second model are a fixed rotation of those of the first
R = sp.Matrix([[1, -1], [1, 1]]) / root2
assert R * R.T == sp.eye(2)  # so (e1 - e2)/sqrt 2 and (e1 + e2)/sqrt 2 are again independent N(0, 1), whatever z is
x_true = mixing(TRUE).subs(dict(zip(S, TRUE["s"])), simultaneous=True)
x_est = mixing(EST).subs(dict(zip(S, EST["s"])), simultaneous=True).subs(dict(zip(E, R * sp.Matrix(E))), simultaneous=True)
assert same(x_true, [mu1 + e1, mu1 + mu2 + e1 + e2]) and same(x_est, x_true)

# ---- both conclusions fail
J, J_hat = graph(TRUE), graph(EST)
support = lambda M: M.applyfunc(lambda c: int(c != 0))
print("J_g =", J.tolist(), "  J_g_hat =", J_hat.tolist())
assert J == sp.Matrix([[0, 0], [1, 0]]) and J_hat == sp.Matrix([[0, half], [0, 0]])
assert support(J) != support(J_hat)
t1, t2 = sp.symbols("t1 t2", real=True)
to_hat = sp.solve(list(mixing(EST).subs({s1: t1, s2: t2}) - mixing(TRUE)), (t1, t2))  # hat s as a function of s and z
print("hat s_2 =", sp.simplify(to_hat[t2]))
assert same([to_hat[t2]], [s2 + w1 / w2 * s1]) and sp.simplify(sp.diff(to_hat[t2], s1)) != 0

# ---- Table 6, Assumption 3.4 and A5
assert len(Z) <= len(X)
assert J[1, 0].is_nonzero and J_hat[0, 1].is_nonzero  # constants, so the edges are the support everywhere


def log_density(model, k):
    """A_k = log p(s_k | z) up to a constant, by the change of variables from eps_k ~ N(0, 1)."""
    eps = sp.solve(model["s"][k] - S[k], E[k])[0]
    return -eps**2 / 2 + sp.log(sp.diff(eps, S[k]))


def independent(vectors):
    """Are these polynomial vector functions of z linearly independent for EVERY s?  Yes if the matrix of their
    coefficients (a row per component and monomial in z) has a 4 x 4 minor that is a nonzero number."""
    polys = [[sp.Poly(c, z1, z2) for c in v] for v in vectors]
    rows = [[p[l].coeff_monomial(m) for p in polys] for l in (0, 1) for m in sorted({m for p in polys for m in p[l].monoms()})]
    dets = (sp.expand(sp.Matrix(c).det()) for c in combinations(rows, 4))
    return any(d.is_number and d != 0 for d in dets)


for model in (TRUE, EST):
    dA = [sp.expand(sp.simplify(sp.diff(log_density(model, k), S[k]))) for k in (0, 1)]
    if model is TRUE:
        assert same(dA, [sp.expand(m * w - s * w**2) for m, w, s in ((mu1, w1, s1), (mu2, w2, s2))])
        assert sp.Poly(dA[0], *Z).coeff_monomial(z1**2 * z2) == 3 and sp.Poly(dA[1], *Z).coeff_monomial(z1 * z2**2) == 2
    V = [[sp.diff(f, z) for z in Z] for f in dA]
    U_printed = [[sp.diff(f, z, 2) for z in Z] for f in dA]  # d^3 A / ds dz_l^2, as printed in A5
    U_proof = [[sp.diff(f, s, z) for z in Z] for f, s in zip(dA, S)]  # d^3 A / ds^2 dz_l, as used in Eq. (47)
    assert independent(V + U_printed) and independent(V + U_proof)
    assert sp.Matrix(V + U_printed).rank() < 2 * len(X) and sp.Matrix(V + U_proof).rank() < 2 * len(X)  # at a single z

# ---- the step on p. 23: J_hs = (d s_k / d hat s_i) at fixed z, and the sum of Eq. (47) for i = 1, j = 2, l = 1
from_hat = sp.solve(list(mixing(TRUE).subs({s1: t1, s2: t2}) - mixing(EST)), (t1, t2))  # s as a function of hat s and z
J_hs = sp.simplify(sp.Matrix([from_hat[t1], from_hat[t2]]).jacobian(S))
assert same(J_hs, [[1, w2 / (2 * w1)], [-w1 / w2, half]]) and J_hs.has(z1) and J_hs.has(z2)
A = [log_density(TRUE, k) for k in (0, 1)]
assert not J_hs.has(*S)  # J_hs does not depend on hat s, so the second terms, with d J_hs / d hat s_j, are 0
eq46 = sum(sp.diff(A[k], S[k], 2) * J_hs[k, 0] * J_hs[k, 1] for k in (0, 1))
eq47 = sum(sp.diff(A[k], S[k], 2, z1) * J_hs[k, 0] * J_hs[k, 1] for k in (0, 1))
print("sum in Eq. (47) for i = 1, j = 2, l = 1:", sp.factor(eq47))
assert sp.simplify(eq46) == 0 and sp.simplify(eq47 + 2 * z1 * (1 + z2**2)) == 0

# ---- x_i + x_i^3 in place of x_i: s stays, and each entry of J_g is multiplied by a positive number.  The map is strictly
# increasing, so the conditional independences stay too.  At z = 0, x_1 + x_1^3 = e1 + e1^3 is not Gaussian.
for model in (TRUE, EST):
    Jm = mixing(model).applyfunc(lambda u: u + u**3).jacobian(S)
    slope = sp.diag(*mixing(model).applyfunc(lambda u: 1 + 3 * u**2))
    assert same(sp.eye(2) - sp.diag(Jm[0, 0], Jm[1, 1]) * Jm.inv(), slope * graph(model) * slope.inv())
mean = lambda f: sum(c * sp.factorial2(k - 1) for (k,), c in sp.Poly(f, e1).terms() if k % 2 == 0)  # for e1 ~ N(0, 1)
cubic = (x_true[0] + x_true[0] ** 3).subs({z1: 0, z2: 0})
assert mean(cubic) == 0 and mean(cubic**4) != 3 * mean(cubic**2) ** 2

# ---- the last argument for a density that is not Gaussian: Gumbel's bivariate logistic law around (mu1, mu2)
a, b, u = sp.exp(mu1 - x1), sp.exp(mu2 - x2), sp.Symbol("u", positive=True)
joint = 1 / (1 + a + b)  # P(X_1 <= x_1, X_2 <= x_2 | z)
density, F2 = sp.diff(joint, x1, x2), joint.subs(x1, sp.oo)  # F2 = F(x_2 | z)
F1 = sp.simplify(sp.diff(joint, x2) / sp.diff(F2, x2))  # F(x_1 | x_2, z)
assert same([density], [2 * a * b / (1 + a + b) ** 3]) and same([F2], [1 / (1 + b)])  # a positive density
assert same([sp.Matrix([F1, F2]).jacobian(X).det()], [density])  # (F1, F2) is uniform on the unit square, whatever z is
g1 = mu1 - sp.log((1 + b) * (1 / sp.sqrt(u) - 1))  # x_1 = g_1(x_2, z, u) for the noise u = F1: the edge x_2 -> x_1
assert same([F1.subs(x1, g1)], [u]) and sp.simplify(sp.diff(g1, x2)) != 0


# ---- Assumption 2.1 for T = 4: (X, Z) is Gaussian; compare all partial covariances with the graph
def equations(model, T=4):
    """[{parent: coefficient}], [noise variance]; the nodes are 4t + (0, 1: z_{t,1}, z_{t,2}; 2, 3: x_{t,1}, x_{t,2})."""
    parents, noise = [{} for _ in range(4 * T)], [Fraction(1)] * (4 * T)
    for t in range(T):
        for j in (0, 1):
            if t:
                parents[4 * t + j] = {4 * t - 4 + j: AR[j]}
            else:
                noise[j] = 1 / (1 - AR[j] ** 2)
            f = sp.Poly(sp.simplify(model["g"][j].subs(S[j], model["s"][j])), *Z, *X, E[j])
            assert f.total_degree() == 1
            c = [f.coeff_monomial(v) for v in (*Z, *X, E[j])]
            parents[4 * t + 2 + j] = {4 * t + i: Fraction(c[i].p, c[i].q) for i in range(4) if c[i] != 0}
            noise[4 * t + 2 + j] = Fraction(str(c[4] ** 2))
    return parents, noise


def connected(parents):
    """conn[a][b][C] == "1" if a and b are d-connected given the set C (a bit mask); all C at once, as bit sets."""
    n = len(parents)
    has = []  # has[i]: the sets C that contain i
    for i in range(n):
        block = ((1 << (1 << i)) - 1) << (1 << i)
        for j in range(i + 1, n):
            block |= block << (1 << j)
        has.append(block)
    below = has[:]  # below[i]: the sets C that contain i or a descendant of i
    for _ in range(n):
        for i in range(n):
            for p in parents[i]:
                below[p] |= below[i]
    conn = []
    for a in range(n):
        up, down = [0] * n, [0] * n  # the walk from a arrives from a child / from a parent
        up[a] = ((1 << (1 << n)) - 1) & ~has[a]
        old = None
        while old != (up, down):
            old = (up[:], down[:])
            for i in range(n):
                for p in parents[i]:
                    up[p] |= (up[i] & ~has[i]) | (down[i] & below[i])
                    down[i] |= (up[p] | down[p]) & ~has[p]
        conn.append([format((up[b] | down[b]) & ~has[b], f"0{1 << n}b")[::-1] for b in range(n)])
    return conn


P = 2**61 - 1  # a number that is nonzero modulo the prime P is nonzero; for separated pairs 0 is the Markov property


def compare(i, C, M, nodes, conn):
    """M: covariances of the nodes outside C given C.  Decide whether node i joins C; compare when all are decided."""
    if i == len(M):
        for a, b in combinations(nodes, 2):
            assert (M[a][b] != 0) == (conn[a][b][C] == "1")
        return
    compare(i + 1, C, M, nodes, conn)
    rest, N, inverse = [k for k in nodes if k != i], [row[:] for row in M], pow(M[i][i], -1, P)
    for a in rest:
        factor = M[a][i] * inverse % P
        for b in rest:
            N[a][b] = (M[a][b] - factor * M[i][b]) % P
    compare(i + 1, C | 1 << i, N, rest, conn)


parents, noise = equations(TRUE)
conn = connected(parents)
assert conn == connected(equations(EST)[0])  # reversing the edge changes no separation
cov = [[Fraction(0)] * len(parents) for _ in parents]
for i, pa in enumerate(parents):  # the numbering is a causal order of the true graph
    for j in range(i):
        cov[i][j] = cov[j][i] = sum(c * cov[p][j] for p, c in pa.items())
    cov[i][i] = noise[i] + sum(c * cov[p][i] for p, c in pa.items())
compare(0, 0, [[c.numerator * pow(c.denominator, -1, P) % P for c in row] for row in cov], list(range(len(cov))), conn)
print("T = 4: partial correlations vanish exactly where the graph separates the variables")
print("OK")
