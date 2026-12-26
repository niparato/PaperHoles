from fractions import Fraction as F


print('Theorem 5.1 (p. 9); transition p. 11; Lemma A.3 p. 15; approximation p. 16')
for h in (1, 128):
    eps = F(1, 8)
    k = 512 * h
    assert 0 < eps < F(1, 2)
    d = eps**2 * k
    w, s = eps * d, d / eps
    assert all(v.denominator == 1 for v in (d, w, s))
    d, w, s = map(int, (d, w, s))
    n = k + 2*d
    stream = tuple(range(n))
    weights = tuple(i + 1 for i in stream)
    assert len(set(stream)) == n and min(weights) > 0

    def f(S):
        return sum(weights[i] for i in S)

    # Each element contributes its fixed positive weight, independently of S.
    assert f(set()) == 0 and f(stream) == n*(n+1)//2
    tau = n
    assert 1 <= tau <= n and F(1, n) > 0 and n % d == 0
    starts = sorted((j*d + tau) % n for j in range(n//d))
    assert starts[:2] == [0, d] and 0 < w < d
    assert starts[-1] + w <= n
    X0 = {stream[0]}
    I, C = set(), X0.copy()
    assert k - 2*s > 0
    for _ in range(k - 2*s):
        C = {u for u in C if f(I | {u}) > f(I)}
        if len(C) <= s:
            break
        raise AssertionError('unexpected sampling step')
    assert not I and C == X0
    old = set()
    assert not (old ^ I)  # all chunks empty
    X = set()
    repaired = set()
    for t in range(w + 1):
        X.add(stream[t])
        if t < w:
            previous = X & (old & I)
            assert not previous
            assert len(repaired ^ X) == 1 and len(X) <= k
            repaired = X.copy()
        else:
            current = X & (I | (X - (X0 - C)))
    assert current == X and len(current) <= k and len(current ^ repaired) == 1
    jump = len(current ^ previous)
    claimed_length = eps**2 * k
    rate = k / claimed_length
    assert claimed_length == d != w and rate == eps**-2
    assert w == h and jump == h + 1 == k//512 + 1
    assert (k//h, d//h, s//h, n//h) == (512, 8, 64, 528)
    if h == 128:
        assert jump > rate
    print(f'h={h}, epsilon={eps}, k={k}, d={d}, w={w}, s={s}, n={n}, P={F(1,n)}')
    print(f'window exit: {len(previous)} -> {len(current)}, jump={jump}, k/d={rate}, ratio={jump/rate}')

# With positive additive weights the filter removes exactly the selected items.
k, eps = 512, F(1, 8)
d = int(eps**2 * k)
s = int(d / eps)
r = k - 2*s
n, tau, t = k + d, 1, k
assert n % d == 0 and 1 <= tau <= n and eps*d == 1
u = max(v for v in ((i + tau) % n for i in range(0, n, d)) if v <= t)
assert u < t < u+d and u == 505 and n == 520
C = set(range(u+1))
I = set()
for _ in range(r):
    C -= I
    assert len(C) > s
    I.add(max(C))  # largest weight i+1, hence eligible
new = set(range(u+1, t+1))
output = I | C | new
assert (len(I), len(C-I), len(new), len(output)) == (384, 122, 7, 513)
assert len(C-I) > s and len(output) > k >= len(I)+s+len(new)
print(f'n={n}, u={u}, active={u+1}, t={t}: {len(I)}+{len(C-I)}+{len(new)}={len(output)}>{k}')


def pairs(q):
    eps, k = F(1, q), q**3
    assert q >= 8 and q % 2 == 0 and 0 < eps < F(1, 2)
    d, w, s = eps**2*k, eps**3*k, eps*k
    assert (d, w, s) == (q, 1, q*q)
    d, w, s = map(int, (d, w, s))
    r = k - 2*s
    # Signed indices j and -j denote a_j and b_j; singletons use fresh groups.
    stream = [v for j in range(1, r+1) for v in (j, -j)] + list(range(r+1, r+q+1))
    weight = {v: (4*r + (v > 0))*abs(v) if abs(v) <= r else F(v-r, q+1)
              for v in stream}
    n = len(stream)
    tau = n-1
    assert n == len(weight) == 2*r+q and min(weight.values()) > 0
    assert n % d == 0 and 1 <= tau <= n and F(1,n) > 0
    starts = sorted((i+tau) % n for i in range(0, n, d))
    assert starts == list(range(q-1, n, q)) and starts[-1] == n-1
    for t in starts:
        final = t == n-1
        if not final:
            assert (t+1) % 2 == 0 and t < 2*r
        C = set(stream[:t+1])
        I, maxima = set(), {}
        for step in range(r):
            # A group's increment max(0, weight - current maximum) is
            # nonnegative and nonincreasing in the current maximum.
            gains = {v: weight[v]-maxima.get(abs(v), 0) for v in C}
            C = {v for v in C if gains[v] > 0}
            if len(C) <= s:
                assert not final
                break
            j = r-step if final else (t+1)//2-step
            v = -j if final else j
            if final:
                assert len(C) == n-step >= r+q+1 > s
                assert (4*r+1)*(j-1) < gains[v] == 4*r*j
                if step:
                    assert gains[j+1] == j+1 <= r
            top = sorted(C, key=gains.get, reverse=True)[:s]
            assert top[int(final)] == v and F(1, gains[v]) > 0
            I.add(v)
            maxima[abs(v)] = weight[v]
        if not final:
            left = min(s//2, (t+1)//2)
            assert C == set(stream[:2*left]) and len(C) <= s
            assert I == set(range(left+1, (t+1)//2+1))
            recent = set(stream[t+1:t+d])
            old = I | C | recent
            assert len(old) <= k
    assert recent == set(stream[2*r:-1]) and len(recent) == q-1
    assert len(old) == r-s//2+s+q-1
    assert I == set(range(-r, 0)) and len(I) <= k
    additions = len(I-old)
    rate = k//d
    assert additions == r-s//2 == q**3-F(5,2)*q**2
    assert F(additions, w*rate) == q-F(5,2) > 1 and rate == eps**-2
    assert len(starts)*w == eps*n and len(starts)*d == n
    print(f'q={q}, d={d}, w={w}, s={s}, r={r}, old={len(old)}, additions={additions}, k/d={rate}')


for q in (8, 10):
    pairs(q)
print('OK')
