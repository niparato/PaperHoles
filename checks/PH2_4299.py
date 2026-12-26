import math

import numpy as np
import sympy as sp

print('Theorem 5.6 (p. 7); 3.9, 3.11, 3.12, 4.6, 5.4; Lemma 5.3 (pp. 6-7), Lemma C.19; Table 1 (p. 9), p. 18, p. 20')
x, y = sp.symbols('x y')
u = sp.sin(sp.pi*x)*sp.sin(sp.pi*y)
assert sp.simplify(u.diff(x, 2)+u.diff(y, 2)+2*sp.pi**2*u) == 0
energy = sp.integrate(u.diff(x)**2+u.diff(y)**2, (x, 0, 1), (y, 0, 1))
assert sp.simplify(energy-sp.pi**2/2) == 0
norm_u = float(sp.sqrt(energy))
print('||u||_V^2 =', energy, ' lower bound ||u||_V/2 =', round(norm_u/2, 4))

LOC = [(0, 1), (1, 2), (2, 0)]


def element(tri):
    """Exact stiffness, mass and Whitney edge mass matrices of a grid triangle; mass is divided by h^2."""
    T = sp.Matrix([[1, a, b] for a, b in tri])
    area = abs(T.det())/2
    g = T.inv()[1:, :]
    dot = g.T*g
    lam = area/12*(sp.ones(3)+sp.eye(3))
    W = sp.Matrix(3, 3, lambda r, s: lam[LOC[r][0], LOC[s][0]]*dot[LOC[r][1], LOC[s][1]]
                  - lam[LOC[r][0], LOC[s][1]]*dot[LOC[r][1], LOC[s][0]]
                  - lam[LOC[r][1], LOC[s][0]]*dot[LOC[r][0], LOC[s][1]]
                  + lam[LOC[r][1], LOC[s][1]]*dot[LOC[r][0], LOC[s][0]])
    return area*dot, lam, W


SHAPES = [[(0, 0), (1, 0), (1, 1)], [(0, 0), (1, 1), (0, 1)]]
ELEMENTS = [element(t) for t in SHAPES]
for _, _, W in ELEMENTS:
    assert W.eigenvals() == {sp.Rational(1, 6): 2, sp.Rational(1, 2): 1}
print('eigenvalues of the Whitney element matrix: 1/6, 1/6, 1/2; one or two triangles per edge: W1 in [1/6, 1]')


def integers(A, factor):
    assert all(t.is_integer for t in factor*A)
    return np.array((factor*A).tolist(), dtype=int)


ELEMENTS = [(integers(A, 2), integers(B, 24), integers(C, 24)) for A, B, C in ELEMENTS]


def assemble(n):
    """2S, 24M/h^2, 24W1 and the incidence matrices, interior vertices first (small integers, exact as floats)."""
    pts = [(i, j) for i in range(n+1) for j in range(n+1)]
    pts.sort(key=lambda z: not all(0 < t < n for t in z))
    num = {z: k for k, z in enumerate(pts)}
    edges, faces = {}, []
    for i in range(n):
        for j in range(n):
            for s, shape in enumerate(SHAPES):
                tri = [num[i+a, j+b] for a, b in shape]
                faces.append((s, tri))
                for a, b in LOC:
                    edges.setdefault(tuple(sorted((tri[a], tri[b]))), len(edges))
    N, m = len(pts), len(edges)
    S, M, W = np.zeros((N, N)), np.zeros((N, N)), np.zeros((m, m))
    D, E = np.zeros((m, N)), np.zeros((len(faces), m))
    for (a, b), k in edges.items():
        D[k, a], D[k, b] = -1, 1
    for f, (s, tri) in enumerate(faces):
        A, B, C = ELEMENTS[s]
        e = [edges[tuple(sorted((tri[a], tri[b])))] for a, b in LOC]
        o = [1 if tri[a] < tri[b] else -1 for a, b in LOC]
        for r in range(3):
            E[f, e[r]] = o[r]
            for c in range(3):
                S[tri[r], tri[c]] += A[r, c]
                M[tri[r], tri[c]] += B[r, c]
                W[e[r], e[c]] += C[r, c]*o[r]*o[c]
    return (n-1)**2, S, M, W, D, E


def load(n):
    """a(u, hat) = 2 pi^2 int u hat, in closed form; same vertex order as in assemble."""
    h = 1/n
    sinc = lambda t: math.sin(t)/t
    k = [(i*h, j*h) for i in range(1, n) for j in range(1, n)]
    return np.array([math.pi**2*h*h*sinc(math.pi*h/2)**2*(math.cos(math.pi*(a-b))-sinc(math.pi*h)*math.cos(math.pi*(a+b)))
                     for a, b in k])


def root(A, p):
    w, Q = np.linalg.eigh(A)
    return (Q*w**p)@Q.T


ratios = []
for n in (4, 8, 16, 32):
    h = 1/n
    k, S2, M24, W24, D, E = assemble(n)
    assert np.array_equal(D.T@W24@D, 12*S2) and not (E@D).any()
    assert M24[:k, :k].sum(axis=1).max() == 24                   # row sums of M are at most h^2
    S, M = S2[:k, :k]/2, M24[:k, :k]*h*h/24
    L = S+2*math.pi**2*M
    mass = np.linalg.eigvalsh(M)
    assert h*h/4 < mass[0] <= h*h/2 and mass[-1] < h*h           # m_h is of order h^2, L >= S
    gap_S, gap_L = np.linalg.eigvalsh(S)[0], np.linalg.eigvalsh(L)[0]
    assert abs(gap_S-8*math.sin(math.pi*h/2)**2) < 1e-10 and 8*h*h <= gap_S < gap_L < 4*math.pi**2*h*h
    if n <= 16:
        W1 = W24/24
        w = np.linalg.eigvalsh(W1)
        assert 1/6-1e-12 < w[0] and w[-1] < 1
        D0 = D[:, :k]@root(S, -.5)@root(L, .5)
        D1 = root(E@E.T, -.5)@E
        assert np.linalg.norm(D0.T@W1@D0-L, 2) < 1e-10 and np.linalg.norm(D1@D0) < 1e-10
        assert np.linalg.norm(D0, 2)**2 <= 6*(8+2*math.pi**2*h*h)
        assert abs(np.linalg.svd(D1, compute_uv=False)-1).max() < 1e-10
    f = load(n)
    c, r = np.linalg.solve(L, f), np.linalg.solve(S, f)
    error = math.sqrt(norm_u**2-2*f@c+c@S@c)
    best = math.sqrt(norm_u**2-f@r)
    R_E = 2*math.pi**2*mass[-1]
    assert error > norm_u/2 and R_E < 2*math.pi**2*h*h
    v = np.array([math.sin(math.pi*i*h)*math.sin(math.pi*j*h) for i in range(1, n) for j in range(1, n)])
    assert v@v >= (v@M@v)/h**2                                    # ||v||_2 >= ||v_h||_{L^2}/h
    ratios.append(error/(best+R_E))
    print('n', n, 'error', round(error, 5), 'best approximation', round(best, 5), 'D_comp 0  R_E', round(R_E, 5),
          'error/(best+R_E)', round(ratios[-1], 3), 'gap/h^2 of S and L', round(gap_S/h**2, 2), round(gap_L/h**2, 2),
          'm_h/h^2', round(mass[0]/h**2, 3))
assert all(b > 2*a for a, b in zip(ratios, ratios[1:]))

print('coordinates orthonormal for a(v,w) + h^-2 int v int w, load int v')
for n in (8, 12, 16):
    h = 1/n
    k, S2, M24, _, D, E = assemble(n)
    S, integral = S2/2, M24.sum(axis=1)*h*h/24
    R = np.linalg.inv(np.linalg.cholesky(S+np.outer(integral, integral)/h**2).T)
    p = R.T@integral/h
    H = R.T@S@R
    edge = p[k:]@p[k:]
    q = np.concatenate([p[:k]*math.sqrt((1-2*edge)/(1-edge)), p[k:]*math.sqrt(2)])
    G = np.eye(len(p))-np.outer(q, q)
    assert np.linalg.norm(H-np.eye(len(p))+np.outer(p, p), 2) < 1e-9 and abs(p@p-1) < 1e-10 and abs(q@q-1) < 1e-10
    assert np.linalg.norm(R[k:, :k]) == 0 and np.linalg.eigvalsh(G)[1] > 1-1e-10
    assert np.linalg.eigvalsh(G[:k, :k]-H[:k, :k])[0] > -1e-10    # coercivity one
    N, (faces, m) = len(p), E.shape
    D0 = np.vstack([G, np.zeros((m-N, N))])                      # I - q q^T and zero rows
    D1 = np.zeros((faces, m))
    D1[0, :N], D1[1:, N:] = q, np.eye(m-N)                       # q^T and an identity block
    assert np.linalg.norm(D0.T@D0-G, 2) < 1e-10 and np.linalg.norm(D1@D0) < 1e-10
    assert np.linalg.norm(D1@D1.T-np.eye(faces)) < 1e-10          # all singular values of D1 are one
    f = R[:, :k].T@integral
    ref, learned = np.linalg.solve(H[:k, :k], f), np.linalg.solve(G[:k, :k], f)
    assert np.linalg.norm(learned-ref/2) < 1e-9*np.linalg.norm(ref)
    drift = np.linalg.norm(G-H, 2)
    assert drift < 3*h and edge < 30*h*h
    print('n', n, 'D_comp 0, gap 1, learned/reference solution 1/2, R_E/h', round(drift/h, 3), 'boundary part/h', round(math.sqrt(edge)/h, 3))
print('OK')
