from fractions import Fraction as F

half = F(1, 2)
h = half
root = (-1, 1)
support = (-half, half)
directions = {-1: half, 1: half}
split = (1,)
b, lam, a, a0, a1 = 1, 2, 1, 1, 0
assert len(split) >= 1 and min(split) >= 0 and sum(split) == 1
assert all(abs(t) == 1 and p == half for t, p in directions.items())
assert sum(directions.values()) == 1
assert b > 0 and lam > 0 and a0 >= 0 and 0 <= a1 <= b
w_root = a0 + a1 * 0
limit = w_root + b * lam * half
assert 0 <= a < limit
mu_density, nu_density = 2, 1
width = support[1] - support[0]
assert width > 0 and mu_density >= nu_density > 0
mu, nu = mu_density * width, nu_density * width
assert nu == 1 and mu == 2 * nu
mass_term = (limit - a) * abs(mu - nu)
assert mass_term == 1


def cost(shift, root_shift):
    left, right = (x + shift for x in support)
    low, high = (r + root_shift for r in root)
    assert low <= left < right <= high
    # Integrate the path length |theta*(x-r)| over r on either side of x,
    # then integrate the two squares over x against the density difference.
    squares = ((right-low)**3 - (left-low)**3 + (high-left)**3 - (high-right)**3) / 3
    paths = sum(p * abs(t) * squares / (2 * (high-low)) for t, p in directions.items())
    second = ((right-root_shift)**3 - (left-root_shift)**3) / (3 * width)
    assert paths / width == (1 + second) / 2
    return second, mass_term + split[0] * (mu_density - nu_density) * paths


m0, original = cost(0, 0)
m1, shifted = cost(h, 0)
_, pulled = cost(0, -h)
_, joint = cost(h, h)
assert shifted == pulled != original == joint
assert shifted - original == F(1, 8)
print('Theorem 3.3 p. 6; (8)-(10), (14); (134)-(135) p. 34')
print('shift, mass term, upper limit:', h, mass_term, limit)
print('second moments:', m0, m1)
print('original, translated, difference:', original, shifted, shifted-original)
print('inverse-translated root interval:', *(r-h for r in root))
print('(135):', pulled, '!=', original, '; joint translation:', joint)
print('OK')
