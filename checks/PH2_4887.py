from sympy import Rational, cos, expand, pi, simplify, sqrt, symbols

print('Theorem 5.1 (p. 9); Theorem F.3, (69) p. 34 to (70) p. 35')
p = 5
I = range(p)
X = (0, 2, 1, 1, 2)
assert p % 2 and len(X) == p
assert all(X[k] == X[-k] for k in I)
assert all(abs(X[k]) != abs(X[l]) for k in I for l in I if k not in (l, -l % p))

# All vectors are real and even, so the sine parts cancel in both transforms.
def wave(k):
    return [cos(2*pi*k*a/p) for a in I]


def transform(z):
    assert all(simplify(z[a]).is_real and z[a] == z[-a] for a in I)
    return [simplify(sum(z[a]*wave(k)[a] for a in I)) for k in I]


x = [z/p for z in transform(X)]
assert tuple(transform(x)) == X and simplify(sum(x)) == 0
print('p =', p, 'DFT =', X)
# With pair energy E, AM-GM bounds the product by (p E / 6)^(3/2).
blocks = 3
pair = 2
A = sqrt(Rational(pair, blocks*p))
C = 4*Rational(p, pair*blocks)**Rational(3, 2)/p**3
assert simplify(C**2 - Rational(2, 27*p**3)) == 0
print('A =', A, 'C = sqrt(2/(%d p^3)) =' % blocks**3, C)
weights = [abs(X[j])**3 for j in (1, 2)]
values = []
for j in (1, 2):
    z = [A*t for t in wave(j)]  # u = v = w
    Z = transform(z)
    norm2 = simplify(sum(t*t for t in z))
    assert blocks*norm2 == 1
    E = [simplify(pair*blocks*Z[k]**2/p) for k in (1, 2)]
    assert Z[0] == 0 and sum(E) == 1 and E[j-1] == 1
    # Equation (64), with all p^2 ordered pairs and centered labels.
    dot = [simplify(sum(z[t]*x[(t-a) % p] for t in I)) for a in I]
    U = simplify(sum((dot[a]+dot[b])**2*dot[(a+b) % p] for a in I for b in I)/p**2)
    reduced = sum(weights[k-1]*Z[k]**3 for k in (1, 2))
    assert simplify(U - 4*reduced/p**3) == 0
    bound = sum(w*e**Rational(3, 2) for w, e in zip(weights, E))
    values.append(simplify(U/C))
    assert values[-1] == bound == weights[j-1]
    print('mode', j, 'block norm squared', norm2, 'E', E, 'U/C', values[-1])

high, low = values
assert high > low > 0
radius = low/high
r = symbols('r', nonnegative=True)
# Replace (1-r^2)^(3/2) by 1-r^2. The remaining gap is nonnegative
# throughout the interval because its linear factor decreases to zero.
gap = low - (high*r**3 + low*(1-r**2))
assert 0 < radius < 1 and expand(gap - r**2*(low-high*r)) == 0
assert low-high*radius == 0
print('local radius in r:', radius, 'gap in U/C:', high-low)
print('OK')
