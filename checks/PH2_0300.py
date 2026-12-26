from itertools import product
from math import prod
from sympy import I, Matrix, Poly, Rational, S, cyclotomic_poly, exp, pi, simplify, sqrt, symbols

# The example: N = 1, psi_S from equation (3), uniform inner product, f = 1 + 1{x = 1} - 1{x = 2}.
N = 1
V = range(20)
psi0 = [1 for x in V]
psi1 = [sum((exp(2*pi*I*a*x/20) for a in range(1, 20)), S.Zero).expand(complex=True).simplify()/sqrt(19) for x in V]
expected = [sqrt(19)] + [-1/sqrt(19)]*19
assert all(simplify(a-b) == 0 for a,b in zip(psi1, expected))
inner = lambda u,v: simplify(Rational(1, len(V))*sum(a*b for a,b in zip(u,v)))
f = [1 + (x == 1) - (x == 2) for x in V]
assert N == 1 and len(f) == 20 and all(isinstance(x, int) and x >= 0 for x in f)
assert inner(psi0, psi0) == inner(psi1, psi1) == 1 and inner(psi0, psi1) == 0
a0, a1 = inner(f, psi0), inner(f, psi1)
expansion = [simplify(a0*u+a1*v) for u,v in zip(psi0,psi1)]
residual = [f[i]-expansion[i] for i in V]
assert a0 == 1 and a1 == 0 and all(x == 1 for x in expansion)
assert f[1] == 2 and f[2] == 0 and residual[1] == 1 and residual[2] == -1
assert inner(residual,psi0) == inner(residual,psi1) == 0
assert psi0[1] == psi0[2] and simplify(psi1[1]-psi1[2]) == 0
assert Matrix([psi0,psi1,f]).rank() == 3
print('N =', N, '; alphabet size =', len(f))
print('psi_1(0) =', psi1[0], '; psi_1(x) for x != 0 =', psi1[1])
print('coefficients =', a0, a1, '; f(1), f(2) =', f[1], f[2])
print('expansion at 1, 2 =', expansion[1], expansion[2])
print('residual at 1, 2 =', residual[1], residual[2], '; residual inner products =', inner(residual,psi0), inner(residual,psi1))

# The repair: characters chi_b(x) = w^(b.x), w = exp(2 pi i/20), one for every vector b.
# A sum of powers of w is reduced exactly, modulo the 20th cyclotomic polynomial; all sums below are integers.
t = symbols('t')
phi = Poly(cyclotomic_poly(20, t), t)
def power_sum(exponents):
    counts = [0]*20
    for e in exponents:
        counts[e % 20] += 1
    r = Poly(counts[::-1], t).rem(phi)
    assert r.degree() <= 0
    return int(r.eval(0))

one_position = [power_sum(c*u for u in range(20)) for c in range(20)]
assert one_position == [20] + [0]*19
print('sum of w^(c t) over t = 0..19, for c = 0 and for c = 1..19:', one_position[0], set(one_position[1:]))

for N in (1, 2):
    X = list(product(range(20), repeat=N))
    dot = lambda b, x: sum(p*q for p,q in zip(b,x))
    # <chi_b, chi_c> depends only on d = b - c: it is 1 for d = 0 and 0 otherwise.
    assert all(power_sum(dot(d,x) for x in X) == (0 if any(d) else 20**N) for d in X)
    F = {x: 1 + (x[0] == 1) - (x[0] == 2) for x in X}
    total, norms = {x: 0 for x in X}, {}
    parts = []
    for s in product((0, 1), repeat=N):                      # s marks the positions in S
        B = [b for b in X if all((v != 0) == bool(m) for v,m in zip(b,s))]
        K = {d: power_sum(dot(b,d) for b in B) for d in X}   # sum of the chi_b with these b
        # K = 19^(|S|/2) psi_S, because psi_S is the product over S of (19 or -1)/sqrt(19)
        assert len(B) == 19**sum(s)
        assert all(K[d] == prod(19 if v == 0 else -1 for v,m in zip(d,s) if m) for d in X)
        # f_S(x) = sum over b of <f,chi_b> chi_b(x) = 20^(-N) sum over y of f(y) K(x - y)
        fS = {x: Rational(sum(F[y]*K[tuple((p-q) % 20 for p,q in zip(x,y))] for y in X), 20**N) for x in X}
        parts.append(fS)
        norms[s] = sum(v*v for v in fS.values())/20**N
        total = {x: total[x]+fS[x] for x in X}
    assert total == F                                        # f = sum_b <f,chi_b> chi_b = sum_S f_S
    assert all(sum(u[x]*v[x] for x in X) == 0 for i,u in enumerate(parts) for v in parts[:i])
    assert sum(norms.values()) == Rational(sum(v*v for v in F.values()), 20**N)
    print('N =', N, ': number of characters = 20^N =', len(X), '= |V|, orthonormal; f equals its character expansion;',
          'printed psi_S = 19^(-|S|/2) * sum of 19^|S| characters')
    print('   squared norms of the parts f_S:', {s: str(v) for s,v in norms.items()})
print('OK')
