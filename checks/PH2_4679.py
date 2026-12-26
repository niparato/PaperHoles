from itertools import product
from sympy import Rational, eye, zeros, sqrt, simplify, symbols, integrate, exp, oo, pi

N = 2
inputs = eye(3).columnspace()
u, v = eye(2).columnspace()
p, q = (u + v)/sqrt(2), (u - v)/sqrt(2)
assert all(x.norm() == 1 for x in inputs)
# Both activations preserve lengths. Integrate squared length with Gaussian weight.
t = symbols('t', real=True)
m0, m2 = [integrate(t**k * exp(-t**2), (t, -oo, oo)) for k in (0, 2)]
for d in (3, 2, 4, 8, 16, 64):
    energy = d*m2*m0**(d-1)
    assert energy.is_finite and energy == d*sqrt(pi)**d/2
    print('energy', d, energy)

scores, before, after = [], [], []
repeats = 0
for i, j in product(range(len(inputs)), repeat=N):
    repeats += i == j
    squares = []
    diagonal = [0, 0]
    for a, b in product((-1, 1), repeat=N):
        A = zeros(2, 3)
        if i == j:
            A[:, i], w = u, a*u
        elif a == b:
            A[:, i], A[:, j], w = p, q, a*p
        else:
            A[:, i], A[:, j], w = u, v, (a*u + b*v)/sqrt(2)
        assert A.norm(2) <= 1 and w.norm() <= 1
        hidden = [(A*inputs[k]).applyfunc(abs) for k in (i, j)]
        assert all(z.norm() <= 1 for z in hidden) and hidden[0].dot(hidden[1]) >= 0
        y = [w.dot(z) for z in hidden]
        diagonal = [max(old, value**2) for old, value in zip(diagonal, y)]
        signed = a*y[0] + b*y[1]
        # Sharp upper bounds: triangle inequality, cancellation, or nonnegative dot product.
        assert signed == (2 if a == b else 0 if i == j else sqrt(2))
        scores.append(signed/N)
        squares.append(signed**2)
    left, right = sum(squares)/len(squares), sum(diagonal)
    assert left == (2 if i == j else 3) and right == 2
    before.append(sqrt(left)/N)
    after.append(sqrt(right)/N)

mean = lambda values: simplify(sum(values)/len(values))
repeat_probability = Rational(repeats, len(before))
assert repeat_probability == Rational(1, 3)
print('repeat, distinct', repeat_probability, 1-repeat_probability)
complexity = mean(scores)
assert simplify(complexity - Rational(1, 2) - 1/(3*sqrt(2))) == 0
bound = 1/sqrt(N)
assert complexity > bound and mean(before) > mean(after) == bound
print('Appendix F, p. 38:', mean(before), '>', mean(after))
print('complexity', complexity, 'bound', bound, 'gap', simplify(complexity-bound))

# Verify all available columns at once, including both sign blocks.
for n in (2, 4, 8):
    d = n**2
    H = zeros(n, n)
    for i, j in product(range(n), repeat=2):
        H[i, j] = (-1)**((i & j).bit_count()) / sqrt(n)
    columns = zeros(2*n, 2*n)
    w = zeros(2*n, 1)
    for offset, sign in ((0, 1), (n, -1)):
        columns[offset:offset+n, offset:offset+n] = H
        for i in range(offset, offset+n):
            w[i] = sign/sqrt(2*n)
    assert columns.T * columns == eye(2*n) and w.norm() == 1
    outputs = w.T * columns.applyfunc(abs)
    assert all(outputs[i] == (1 if i < n else -1)/sqrt(2) for i in range(2*n))
    # For a given sample position, count tuples avoiding its index elsewhere.
    singleton = Rational(d * (d-1)**(n-1), d**n)
    lower = singleton * outputs[0]
    assert singleton == (1-Rational(1, n**2))**(n-1)
    assert singleton >= 1-Rational(n-1, d)
    if n >= 4:
        assert lower > 1/sqrt(n)
    print('Walsh', n, 'singleton probability', singleton, 'lower bound', lower)
print('OK')
