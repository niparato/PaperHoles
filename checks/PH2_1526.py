from fractions import Fraction as F
from math import log

mu = (F(1), F(0))
M = ((F(0), F(1)), (F(0), F(1)))
n = 1
assert sum(mu) == 1 and all(x >= 0 for x in mu)
assert all(sum(row) == 1 and all(x >= 0 for x in row) for row in M)

def push(p):
    return tuple(sum(p[i] * M[i][j] for i in range(2)) for j in range(2))

p = tuple((mu[i] + push(mu)[i]) / (n + 1) for i in range(2))
image = push(p)
assert sum(p) == sum(image) == 1
# f''(t) = -2/t^3 is negative for every positive t.
# f(1/x)=1-x for x>0 and the latter extends to x=0.
reward = lambda x: 1 - x
left, right = reward(p[1]), reward(image[1])
assert left != right and left - right == F(1, 2)
print('Theorem 3.2, equation (24), proof p. 19; Theorem 2.1')
print('mu M =', push(mu), 'p_pi =', p, 'h_M(p_pi) =', image)
print('state 2 rewards:', left, right, 'difference:', left-right)

nu = (F(1, 4), F(3, 4), F(0))
delta = (F(0), F(0), F(1))
K = ((1, 0), (1, 0), (0, 1))
reverse = (nu, delta)


def apply(law, kernel):
    return tuple(sum(x*y for x, y in zip(law, col, strict=True))
                 for col in zip(*kernel))


for row in K + reverse:
    assert min(row) >= 0 and sum(row) == 1
assert tuple(apply(row, K) for row in reverse) == ((1, 0), (0, 1))
vol = (1, 1, 1)
merged_vol = apply(vol, K)
assert merged_vol == (2, 1)


def restarted_laws(start, kernel, times=6):
    """State laws of the interaction that restarts from `start` after each
    episode of length n = 1 and begins at a uniformly random step."""
    first = tuple(x/2 for x in start)
    second = apply(first, kernel)
    laws = []
    for _ in range(times):
        laws.append(tuple(x+y for x, y in zip(first, second)))
        first, second = tuple(sum(second)*x for x in start), apply(first, kernel)
    return laws


# Repair of (24): with the restart the state law is the occupancy at every time.
assert set(restarted_laws(mu, M)) == {p}
print('state laws with restart:', restarted_laws(mu, M, 3))

# Occupancies and recovery identities are affine in q,
# so checking both endpoints proves them on the entire interval.
for q in (F(0), F(1), F(1, 2)):
    policy = (q, 1-q)
    assert min(policy) >= 0 and sum(policy) == 1
    transition = (apply(policy, reverse),) * 3
    occ = tuple((x+y)/(n+1) for x, y in zip(nu, apply(nu, transition)))
    assert occ == ((1+q)/8, 3*(1+q)/8, (1-q)/2)
    assert min(occ) >= 0 and sum(occ) == 1
    masses = apply(occ, K)
    assert apply(masses, reverse) == occ
    d = masses[0] / merged_vol[0]
    assert occ[:2] == (d/2, 3*d/2)
    assert set(restarted_laws(nu, transition)) == {occ}
    if q == 0:
        p0 = occ
    print('q =', q, 'occupancy:', occ)

merged = apply(p0, K)
density = tuple(x/v for x, v in zip(merged, merged_vol))
assert min(p0 + density) > 0
assert merged == (F(1, 2), F(1, 2)) and density == (F(1, 4), F(1, 2))
ratios = tuple(x/density[0] for x in p0[:2])
assert ratios == (F(1, 2), F(3, 2))
# log is strictly concave (second derivative -1/t^2).
args = tuple(1/x for x in p0)
assert args == (8, F(8, 3), 2)
before = sum(x*log(t) for x, t in zip(p0, args))
after = sum(x*log(1/d) for x, d in zip(merged, density))
fiber_left = sum(x*log(t) for x, t in zip(p0[:2], args[:2]))
fiber_right = merged[0]*log(1/density[0])
assert fiber_left < fiber_right and before < after
assert abs((after-before)-(fiber_right-fiber_left)) < 1e-14
print('(26), (81), (83), (84), (86), (87), p. 20:', merged_vol, density, ratios)
print('merged fiber:', fiber_left, fiber_right)
print(f'per step: {before:.6f} {after:.6f} gap {after-before:.6f}')

# Repair of (26): a density that is constant on the fiber keeps its values when
# the states are merged, so both sides of (26) agree for every f.
flat = (F(1, 4), F(1, 4), F(1, 2))
flat_merged = tuple(x/v for x, v in zip(apply(flat, K), merged_vol))
assert flat_merged == (flat[0], flat[2])
# For two merged states with reference masses l*x and (1-l)*y and densities 1/x
# and 1/y, (86) reads l*f(x) + (1-l)*f(y) <= f(l*x + (1-l)*y).
for x, y, l in ((F(1), F(3), F(1, 4)), (F(2), F(5), F(2, 3))):
    refs = (l*x, (1-l)*y)
    probs = (refs[0]/x, refs[1]/y)
    assert probs == (l, 1-l) and sum(refs)/sum(probs) == l*x + (1-l)*y
print('constant on the fiber:', flat, 'merged density:', flat_merged)
print('OK')
