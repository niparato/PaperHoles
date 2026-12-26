from cmath import exp
from math import cos, pi, sin

from sympy import I, Rational, diag, eye, expand, simplify, sqrt, symbols, zeros

# z = exp(ix); conjugation on the circle sends z to 1/z.
z = symbols('z')
e1, e2 = eye(4).col(0), eye(4).col(1)
phi = (z + 1/z)/2 * e1 + z*(z - 1/z)/(2*I) * e2


def norm2(v):
    return simplify((v.H * v)[0].subs(z.conjugate(), 1/z))


assert norm2(phi) == 1
b = {k: phi.applyfunc(lambda f: expand(f).coeff(z, k)) for k in range(-2, 3)}
b = {k: v for k, v in b.items() if not v.is_zero_matrix}
assert norm2(phi - sum((v*z**k for k, v in b.items()), zeros(4, 1))) == 0
assert b == {-1: e1/2, 1: e1/2, 0: I*e2/2, 2: -I*e2/2}
assert sum(map(norm2, b.values())) == 1


def hamiltonian(m):
    band = list(range(1-m, m))
    H = diag(*(band + [0]*(2**m - len(band))))
    assert H.shape == (2**m, 2**m) and H.is_hermitian
    assert set(band) <= set(H.diagonal())
    return H


K = max(map(abs, b))
assert set(b) <= set(hamiltonian(K+1).diagonal())
H = hamiltonian(2)
W = eye(4)
gamma = (e1 + I*e2)/sqrt(2)
assert norm2(gamma) == 1 and W.H*W == eye(4)
a = {k: W*diag(*(int(t == -k) for t in H.diagonal()))*gamma for k in b}
assert all((u.H*v)[0] == 0 for k, u in a.items() for j, v in a.items() if k != j)
assert sum(map(norm2, a.values())) == 1
model = (a[-1].H*a[1])[0]
target = (b[-1].H*b[1])[0]
assert model == 0 and target == Rational(1, 4)
print('Theorem 3.1, (10), (12), (13); Appendix D p. 17: inner products', model, target)

# Cauchy-Schwarz on the two grouped coefficient norms, with total energy <= 1.
weights = []
for j, k, sign in [(-1, 1, 1), (0, 2, -1)]:
    assert b[j] == sign*b[k]
    weights.append(sqrt(norm2(b[j])))
cap = sqrt(sum(w**2 for w in weights))
gap = simplify(2 - 2*cap)
eps = Rational(1, 2)
assert cap == 1/sqrt(2) and gap == 2-sqrt(2) and gap > eps**2 > 0
psi = W*diag(*(z**(-t) for t in H.diagonal()))*gamma
assert simplify(psi - (z*e1 + I*e2)/sqrt(2)) == zeros(4, 1)
assert norm2(psi) == 1 and norm2(phi-psi) == gap
assert sum((b[k].H*a[k])[0] for k in b) == cap
print('Overlap bound:', cap, 'minimum squared error:', gap, 'epsilon:', eps)


def half_period_overlap(v):
    return norm2(v.H * v.subs(z, -z))


assert half_period_overlap(psi) == norm2(gamma.H * diag(*((-1)**t for t in H.diagonal())) * gamma)
f = expand(half_period_overlap(phi))
assert simplify(f - ((z**2 + z**-2)/2)**2) == 0
# The period average is the constant Laurent coefficient.
variance = expand((f - f.coeff(z, 0))**2).coeff(z, 0)
# Squaring the overlap difference bound, use (r+s)^2 <= 2(r^2+s^2)
# and equal period averages of the two shifted squared distances.
factor = (norm2(phi) + norm2(psi))**2 * 2 * 2
phase_gap = variance / factor
assert variance == Rational(1, 8) and phase_gap == Rational(1, 128) > 0
print('Variance:', variance, 'factor:', factor, 'phase-adjusted MSE lower bound:', phase_gap)


def three_layers(K, points=400):
    """Mean squared error of the three-layer circuit for the same phi: N=1, D=2, frequencies in -3M..3M."""
    M, ks = 2*K + 1, range(-K, K+1)

    def f(x):
        return {1: cos(x), 2: exp(1j*x)*sin(x)}

    def u(x):
        return {k: exp(-1j*k*x)/M**0.5 for k in ks}

    def dot(p, q):
        return sum(complex(p[k]).conjugate()*q[k] for k in p)

    # Layers 2 and 3 multiply e_l (x) v_k by exp(-i a x) and exp(i (a+k) x); all eigenvalues used must differ.
    second = {(l, k): l*M + k for l in (1, 2) for k in ks}
    third = {(l, k): -(a+k) for (l, k), a in second.items()}
    for used in (second, third):
        assert len(set(used.values())) == 2*M and max(map(abs, used.values())) <= 3*M
    grid = [2*pi*j/M for j in range(M)]
    base = [u(y) for y in grid]
    assert all(abs(dot(p, q) - (p is q)) < 1e-12 for p in base for q in base)
    total = 0
    for j in range(points):
        x = 2*pi*j/points
        state = dict.fromkeys(second, 0)
        for y, uy in zip(grid, base):  # W2 sends u_y to phi(y) (x) u_y
            weight = dot(uy, u(x))
            for l, k in state:
                state[l, k] += weight*f(y)[l]*uy[k]
        state = {s: v*exp(-1j*second[s]*x)*exp(-1j*third[s]*x) for s, v in state.items()}
        out = {l: sum(state[l, k] for k in ks)/M**0.5 for l in (1, 2)}  # W4 sends e_l (x) u_0 to e_l
        rest = sum(abs(v)**2 for v in state.values()) - sum(abs(v)**2 for v in out.values())
        total += rest + sum(abs(out[l] - f(x)[l])**2 for l in out)
    return total/points


for K in (1, 2, 4):
    error = three_layers(K)
    assert abs(error - 2/(2*K+1)) < 1e-12
    print('Three layers, K =', K, 'mean squared error:', Rational(2, 2*K+1))
assert Rational(2, 9) < eps**2
print('OK')
