from fractions import Fraction as Q

K, eta = 1, Q(1, 7)
L, G = 1, 1
sigma, sigma_g, tau = 0, 0, 0
zero = (0, 0)


def h(x):
    return Q(x*x, 2) if abs(x) <= 1 else abs(x)-Q(1, 2)


def dh(x):
    return min(1, max(-1, x))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def scale(s, a):
    return tuple(s*x for x in a)


def norm2(a):
    return sum(x*x for x in a)


def preserve(v, axis):
    """(I-P)v, where P projects onto the average raw update of the previous task."""
    if axis == zero:
        return v
    coeff = Q(sum(x*y for x, y in zip(axis, v)))/norm2(axis)
    return sub(v, scale(coeff, axis))


# The derivative is affine on each piece and continuous at both knots.
for lo, hi in [(-2, -1), (-1, 1), (1, 2)]:
    assert abs(dh(hi)-dh(lo)) <= L*(hi-lo)
for x in map(Q, (-1, 1)):
    assert h(x) == abs(x)-Q(1, 2) and dh(x) == x
assert 0 < eta <= Q(1, 4*L) and eta <= 1


def step(history, grad, cache, axis, add_back=False):
    # One point, one client: both averages have a single summand.
    w = history[-1]
    version = len(history)-1
    received = history[version]
    sample = grad(received)
    local = grad(w)
    global_grad = scale(Q(1, K), local)
    assert sample == local == global_grad
    assert norm2(sub(sample, local)) <= sigma**2
    assert norm2(sub(local, global_grad)) <= sigma_g**2
    assert 0 <= len(history)-1-version <= tau and received == w
    trained = sub(received, sample)  # one full gradient step of size 1
    raw = sub(trained, received)
    assert raw == scale(-1, sample)
    delta = sub(raw, cache)
    assert max(map(norm2, (cache, raw, delta))) <= G**2
    g = scale(Q(1, K), preserve(delta, axis))
    if add_back:
        g = scale(Q(1, K), preserve(tuple(x+y for x, y in zip(delta, cache)), axis))
        assert g == preserve(raw, axis)
    return sub(w, scale(-eta, g)), raw, delta, g, preserve(global_grad, axis)


bias_bound = 2*L**2*eta**2*tau**2*(G**2+Q(sigma**2, K))+2*sigma_g**2


def run(R, add_back=False):
    """One round on h(x-2), then R rounds on h(y): both sides of (9), last y, error in (16)."""
    w, axis, *_ = step([(-eta, Q(2))], lambda v: (dh(v[0]-2), 0), zero, zero)
    assert w == (0, 2) and axis == (1, 0)
    initial, minimum = h(w[1]), h(Q(0))
    assert initial == Q(3, 2) and minimum == 0 and dh(0) == 0
    history, cache = [w], zero
    total = drift = 0
    previous = bias = None
    for r in range(R):
        p = tuple(x*y/norm2(axis) for x in axis for y in axis)
        assert p == (1, 0, 0, 0)
        if previous is not None:
            drift += norm2(sub(p, previous))
        previous = p
        new, raw, delta, g, a = step(history, lambda v: (0, dh(v[1])), cache, axis, add_back)
        total += norm2(a)
        if not add_back:
            assert w[1] > 1 and raw == (0, -1) and a == (0, 1)
            assert new == (0, 2-eta)
            if r:
                assert delta == g == zero and w == new
                bias = norm2(sub(g, a))
                assert delta != a and bias > bias_bound
        cache, w = raw, new
        history.append(w)
    assert drift == 0
    rhs = (4*(initial-minimum)/(eta*R) + 6*L**2*eta**2*tau**2*G**2
           + 6*sigma_g**2 + 2*L*eta*sigma**2*(3*L*eta*tau**2+1)/K + 3*G**2*drift)
    return Q(total, R), rhs, w[1], bias


R = 49
lhs, rhs, last, bias = run(R)
assert lhs == 1 and rhs == Q(6, 7) and lhs > rhs
print('Theorem 5.6, Assumptions 5.1-5.4, R =', R, 'eta =', eta)
print('(9):', lhs, '>', rhs, 'final y:', last)
print('p. 15, (16):', bias, '>', bias_bound)

for rounds in (43, 100, 400):
    left, right, *_ = run(rounds)
    assert left == 1 > right and right*rounds == 42
    print('R =', rounds, 'left side', left, 'right side', right, '=', right*rounds, '/ R')

# Any raw updates of norm at most 7: only the last one stays in the model.
updates = [(0, -7), (3, -6), (-2, 5), (0, 0), (4, -5), (0, 7)]
assert all(norm2(u) <= 7**2 for u in updates)
w, cache, total, lowest = (Q(0), Q(2)), zero, 0, Q(2)
for r in range(R):
    lowest = min(lowest, w[1])
    total += dh(w[1])**2
    u = updates[r % len(updates)]
    w = sub(w, scale(-eta, preserve(sub(u, cache), (1, 0))))
    cache = u
    assert w == (0, 2+eta*u[1])
assert lowest == 1 and Q(total, R) == 1
print('raw updates of norm at most 7: smallest y', lowest, 'left side', Q(total, R))

left, right, *_ = run(R, add_back=True)
assert left <= right
print('cached update added back: left side', f'{float(left):.2f}', '<=', right)
print('OK')
