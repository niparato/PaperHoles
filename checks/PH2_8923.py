from sympy import Matrix, Rational, diag, eye, ones, zeros

print('Theorem 4.3 (p. 5); Assumption 3.1; Section 4.2; Lemma 4.2, Eq. (19) (p. 14)')
n = 7
V = range(n)
I = eye(n)
t = [-1, -2, -3, -4, -5, -6, 21]
X = Matrix([[1, u] for u in t])
a = ones(1, n) * X / n
assert a == Matrix([[1, 0]])
cosines = [a.dot(X.row(i)) / (a.norm() * X.row(i).norm()) for i in V]
order = sorted(V, key=cosines.__getitem__)
assert order == list(reversed(V)) and len(set(cosines)) == n
print('t =', t, 'ascending order:', order)
inputs = []
times = []
for step in (3, -3):
    edges = {(i, (i+s) % n) for i in V for s in (2, step)} | {(0, 6), (6, 0)}
    for i, j in zip(order, order[1:]):
        edges.update([(i, j), (j, i)])
    edges.update((i, i) for i in V)
    S = (0, 1, -1, 2, step)
    assert edges == {(i, (i+s) % n) for i in V for s in S}
    A = Matrix(n, n, lambda i, j: int((i, j) in edges))
    assert all(A[i, i] and A[i, (i+1) % n] for i in V)  # loops and spanning cycle
    degrees = A * ones(n, 1)
    assert degrees == A.T * ones(n, 1) == 5 * ones(n, 1)
    P = diag(*degrees).inv() * A
    assert all(P[i, j] == Rational(1, 5) for i, j in edges)
    pi = ones(1, n) / n
    assert pi * P == pi and sum(pi) == 1 and min(pi) > 0
    Pi = diag(*pi)
    T = zeros(n)
    for i, j in edges:
        b = I[:, i] - I[:, j]
        T += P[i, j] * b * b.T
    W = Pi * T
    inputs.append((T, W, Pi))
    F = diag(*(pi[i] * sum(P.row(i)) for i in V))
    recovered = Pi.inv() * (F - W)
    assert F == Pi and recovered == I - T
    assert recovered[0, 1] == Rational(2, 5) != P[0, 1] == Rational(1, 5)
    print('step', step, 'Eq. (19), entry (0,1):', P[0, 1], 'vs', recovered[0, 1])

    Q = ones(n, n) / n
    D = (T + Q).inv() - Q
    assert T * D == D * T == I - Q and D * T * D == D and T * D * T == T
    d = I[:, 0] - I[:, 1]
    prediction = n * (d.T * D * d)[0]
    assert prediction == Rational(800, 113)
    h = zeros(n, 1)
    h[1:, :] = (I - P)[1:, 1:].inv() * ones(n-1, 1)
    assert h[0] == 0 and all(5*h[i] - sum(h[(i+s) % n] for s in S) == 5 for i in V if i)
    actual = h[1] + h[6]
    Z = (I - P + Q).inv() - Q
    assert Z != D and actual == n * (d.T * Z * d)[0]
    assert actual > prediction
    times.append(actual)
    print('Eq. (9):', prediction, 'weighted alternative:', n * prediction)
    print('h:', list(h), 'commute:', actual, 'shortfall:', actual - prediction)
assert inputs[0] == inputs[1]
assert times == [Rational(2870, 211), Rational(21245, 1583)] and times[0] != times[1]
print('OK')
