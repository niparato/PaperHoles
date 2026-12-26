from math import prod
from sympy import Matrix, Poly, diff, expand, factorial2, symbols

print('Theorem 4.2 (p. 5), Eq. (2), Assumption 3.4, Appendix A.4 (p. 17)')
x, z, y, u, v = symbols('x z y u v', real=True)
f = z**3 - 4*z
# Independent standard normal inputs: root x and innovations u, v.
nodes = (x, z, y)
noise = (x, u, v)
local = (x, x + u, f + v)
parents = {}
for i, (node, rhs, n) in enumerate(zip(nodes, local, noise)):
    pa = (rhs - n).free_symbols
    assert pa <= set(nodes[:i]) and len(pa) <= 1
    assert diff(rhs, n) == 1 and rhs.is_polynomial()
    parents[node] = pa
assert parents == {x: set(), z: {x}, y: {z}}
current = {node: set() for node in nodes}
assert current[x] == parents[x]
assert current[y] >= parents[x] & parents[y]
# Inverse noise map: unit Jacobian, one density factor per node.
inverse = Matrix([node - (rhs - n) for node, rhs, n in zip(nodes, local, noise)])
assert inverse.jacobian(nodes).det() == 1
Z = local[1]
Y = local[2].subs(z, Z)
assert inverse.subs({y: Y, z: Z}) == Matrix(noise)


def mean(p):
    # Integrate over U,V using independence and normal moments.
    return expand(sum(c * prod(factorial2(k-1) if k % 2 == 0 else 0 for k in powers)
                      for powers, c in Poly(p, u, v).terms()))


moments = [mean(u**k) for k in range(7)]
assert moments == [1, 0, 1, 0, 3, 0, 15]
print('Normal moments:', moments)
m = mean(Y)
assert m == x**3 - x
print('Conditional mean:', m)
# Literal non-ancestor split on p. 17, with no parents of Y fitted.
pa1 = current[y] | (parents[y] - parents[x])  # X is a root
assert pa1 == {z}
term = f.subs(z, Z)
assert mean(term) == m and mean(term).subs(x, 2) != mean(term).subs(x, 0)
print('Conditional mean of parent contribution:', mean(term))
variances = []
for a in (0, 1):
    p = Y.subs(x, a)
    assert mean(p) == 0
    var = mean((p - mean(p))**2)
    variances.append(var)
    print('x =', a, 'Y =', expand(p), 'mean =', mean(p), 'variance =', var)
assert variances == [8, 29]
# A common-noise monotone coupling with equal means forces equal laws.
gap = variances[1] - variances[0]
assert gap == 21 and gap != 0
print('Variance gap:', gap)
print('OK')
