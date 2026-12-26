from itertools import permutations, product
from sympy import Matrix, Rational, cancel, diff, eye, limit, oo, symbols

print('Theorem 3.1 (14)-(15), Definitions 2.6-2.7, Section 2.1; p. 15 (32)-(33)')
x, w, u, v, f, g = symbols('x w u v f g', real=True)
m = Matrix([1, 1])
E, F = Matrix([u, v]), Matrix([f, g])


def R(t):
    return Matrix([[1-t*t, -2*t], [2*t, 1-t*t]]) / (1+t*t)


def equal(a, b):
    assert (a-b).applyfunc(cancel).is_zero_matrix


# Independent standard normal coordinates throughout. The only denominator
# in the mechanisms and the two mutually inverse mixing maps is positive.
assert (1+x*x).is_positive
equal(R(x).T*R(x), eye(2))
equal(R(x)*R(x).T, eye(2))
a, b = R(x)*m
base, fork = m+E, R(x)*m+E
for leaves in (base, fork):
    latent = Matrix([x, *leaves])
    assert latent.jacobian([x, u, v]).det() == 1
    equal(leaves.subs({u: 0, v: 0}) + E, leaves)
    assert all(old != new for old, new in zip(leaves, E))
assert not base.has(x)
for mean in (a, b):
    assert mean.subs(x, 0)**2 != mean.subs(x, 2)**2
    print('leaf means at 0 and 2:', mean.subs(x, 0), mean.subs(x, 2))
# Conditional independence reduces the covariance to that of the two
# conditional second moments. Their centered versions are negatives.
second = [cancel(t**2 + 1) for t in (a, b)]
assert cancel(a*a + b*b) == 2
assert cancel(sum(second)) == 4
print('conditional second moments:', second)

vertices = frozenset([1, 2, 3])
L = frozenset([2, 3])
weights = {L: Rational(1, 2), vertices: Rational(1, 2)}
assert sum(weights.values()) == 1 and min(weights.values()) > 0
assert all(sum(p for S, p in weights.items() if i in S) > 0 for i in vertices)
assert all(len(S) > 1 for S in weights)
for S, p in weights.items():
    xp = 1+w if 1 in S else x
    post = Matrix([xp, *F])
    for i in S:
        assert post[i-1].free_symbols == [{w}, {f}, {g}][i-1]
    assert post.jacobian([w if 1 in S else x, f, g]).det() == 1
    # Given pre-intervention noises, leaf differences have a density:
    # equality of pre- and post-intervention leaves has probability zero.
    for leaves in (base, fork):
        assert (F-leaves).jacobian([f, g]).det() == 1
    # Given roots, the observed leaves are affine in (E,F).
    obs = (R(x).T*fork).col_join(R(xp).T*F)
    ref = base.col_join(F)
    noise = E.col_join(F)
    J = obs.jacobian(noise)
    equal(obs-J*noise, ref-noise)
    equal(J*J.T, eye(4))
    print(S, p, 'roots:', x, xp, 'conditional mean:', (ref-noise).T, 'covariance: I4')


def quotient(edges):
    nd = []
    for S in weights:
        reached = S
        for _ in vertices:
            reached = reached.union(j for i, j in edges if i in reached)
        nd.append(vertices - reached)
    assert nd == [vertices-L, frozenset()]
    assert not any(L <= N for N in nd)
    sig = {i: tuple(i in N for N in nd) for i in vertices}
    block = {i: frozenset(j for j in vertices if sig[i] == sig[j]) for i in vertices}
    blocks = set(block.values())
    arrows = {(block[i], block[j]) for i, j in edges if block[i] != block[j]}
    print('nd:', nd, 'blocks:', blocks, 'edges:', arrows)
    return blocks, arrows


edges = {(1, 2), (1, 3)}
P, G = quotient(set())
Q, H = quotient(edges)
assert P == Q == {vertices-L, L} and not G and H == {(vertices-L, L)}
for contract in (False, True):
    sizes = []
    for images in product(P, repeat=len(vertices)):
        phi = dict(zip(vertices, images))
        if all((phi[i], phi[j]) in G or (contract and phi[i] == phi[j]) for i, j in edges):
            sizes.append(len(set(images)))
    assert len(P) not in sizes
    assert sizes == ([1, 1] if contract else [])
    print('contraction:', contract, 'image sizes:', sizes)

# Inverse mixing on a fixed leaf vector varies with the root.
y, z = symbols('y z', real=True)
leaf_map = R(x)*Matrix([y, z])
difference = leaf_map.subs(x, 1) - leaf_map.subs(x, 0)
assert difference.jacobian([y, z]).det() != 0
print('leaf map difference:', difference.T)

# Every vertex targeted alone: the chain 1->2->3 with a plane at vertex 3 and
# the targets {1}, {2}, {3}. Vertex 3 of the comparison is R(z1)*z3.
p, q = symbols('p q', real=True)


def third(z2):
    return Matrix([z2, 0]) + E


def seen(z1, z3):
    return R(z1).T*z3


equal(seen(x, R(x)*third(x+w)), third(x+w))
after = {1: (p, p+w), 2: (x, q)}
for i, (z1, z2) in after.items():
    equal(seen(z1, R(z1)*third(z2)), third(z2))
    print('chain, target', i, 'same observed pair')
J = seen(x, F).jacobian(F)
equal(seen(x, F), J*F)
equal(J*J.T, eye(2))
print('chain, target 3: observed redraw has covariance I2 given all other noises')

# The chain is faithful: Gaussian, with 1 and 3 independent only given 2.
A = Matrix([[1, 0, 0, 0], [1, 1, 0, 0], [1, 1, 1, 0], [0, 0, 0, 1]])
C = A*A.T
coords = {1: [0], 2: [1], 3: [2, 3]}


def partial(i, j, k=None):
    I, J2 = coords[i], coords[j]
    if k is None:
        return C.extract(I, J2)
    K = coords[k]
    return C.extract(I, J2) - C.extract(I, K)*C.extract(K, K).inv()*C.extract(K, J2)


assert all(not partial(*t).is_zero_matrix for t in [(1, 2), (1, 3), (2, 3), (1, 2, 3), (2, 3, 1)])
assert partial(1, 3, 2).is_zero_matrix

# The comparison has every edge, so no pair may be independent.
s, t, y1, y2 = symbols('s t y1 y2', real=True)
mean = R(s)*Matrix([t, 0])
logp = -(s**2 + (t-s)**2 + (y1-mean[0])**2 + (y2-mean[1])**2)/2
assert limit(cancel(diff(logp, s, t)), s, oo) == 1      # 1 and 2, given 3
assert diff(mean[0], s) != 0 and diff(mean[0], t) != 0  # 3 with 1 given 2, with 2 given 1
alone = mean.subs(t, s)                                 # E(z3 | z1 = s)
assert alone.subs(s, 0) != alone.subs(s, 1)             # 1 and 3
assert cancel(mean.dot(mean)) == t**2                   # E(|z3|^2 | z2 = t) = t^2 + 2

chain = {(1, 2), (2, 3)}
full = chain | {(1, 3)}
for name, arrows in (('chain', chain), ('comparison', full)):
    nd = []
    for i in (1, 2, 3):
        reached = frozenset([i])
        for _ in vertices:
            reached = reached.union(j for k, j in arrows if k in reached)
        nd.append(vertices - reached)
    assert nd == [frozenset(), frozenset([1]), frozenset([1, 2])]
    assert len({tuple(i in N for N in nd) for i in vertices}) == 3
    print(name, 'edges:', sorted(arrows), 'every vertex is its own block')
maps = [phi for phi in permutations((1, 2, 3))
        if all((phi[i-1], phi[j-1]) in chain for i, j in full)]
assert not maps
print('surjective homomorphisms from the comparison onto the chain:', len(maps))
print('OK')
