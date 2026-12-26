from fractions import Fraction as Q


D, G, top = Q(5, 3), 1, Q(4, 3)
assert D**2 == 1 + top**2
A = Q(7, 12)


def run(N):
    assert N >= 4 and N % 2 == 0
    T = N*(N+1)+1
    eps, L = Q(1, 8*N*N), Q(1, 4)-Q(1, 8*N)
    H = lambda i: 1-Q(3*i, 4*N)
    assert H(N) == Q(1, 4) > L > 0
    # Each triple represents a*s + b*h + c <= 0 in global coordinates.
    S = [(1, 0, -1), (-1, 0, 0), (0, 1, -top), (0, -1, 0)]
    def value(rows, point):
        s, h = point
        return max(a*s+b*h+c for a, b, c in rows)

    def extend(rows):
        assert all(a*a+b*b <= G**2 for a, b, c in rows)
        for s in (0, 1):
            assert value(rows, (s, Q(1, 4))) <= 0
        S.extend(rows)

    # A feasible vertical foot on a horizontal bound is the nearest point
    # when the target lies beyond that bound in the same vertical line.
    x = (0, top)
    assert value(S, x) <= 0
    total = 0
    directions, heights = {}, {}
    for i in range(N):
        sign, offset = (1, 0) if i % 2 == 0 else (-1, 1)
        assert N*eps+A/N == Q(17, 24*N) < H(i)-H(i+1)
        for k in range(N+1):
            t = i*(N+1)+1+k
            z = H(i)-k*eps
            assert value(S, x) <= 0
            if k == 0:
                assert x[0] == offset
                y = x  # zero gradient
                rows = [(0, -1, L), (0, 1, -z)]
            else:
                p2 = t/(N*D)**2
                eta2 = D**2/(G**2*t)
                assert p2 <= Q(3, 4)**2 and p2+Q(1, 4) <= Q(13, 16) <= G**2
                assert eta2*p2 == Q(1, N)**2 and eta2/4 > 0
                assert x == (offset+sign*Q(k-1, N), z+eps)
                y = (x[0]+sign*Q(1, N), x[1])
                assert (0, 1, -y[1]) in S and value(S, y) <= 0
                rows = [(0, 1, -z), (-sign*A/(2*k), Q(1, 2),
                                      (A/k*(Q(k, N)-offset)-z)/2)]
            for s in (0, 1):
                for h in (L, H(i+1)):
                    assert value(rows, (s, h)) <= 0
            g = value(rows, x)
            if k:
                assert A/(N*k) > eps and g == eps/2+A/(2*N*k)
            else:
                assert g == (Q(1, 3) if not i else Q(5, 8*N))
            total += max(g, 0)
            extend(rows)
            foot = (y[0], z)
            assert (0, 1, -z) in S and value(S, foot) <= 0 and y[1] > z
            directions[t] = 1
            heights[t] = z
            if t == 3:
                # Exact distance: orthogonal foot on the sloping face.
                a, b, c = rows[1]
                r = (a*x[0]+b*x[1]+c)/(a*a+b*b)
                q = (x[0]-r*a, x[1]-r*b)
                assert r > 0 and value(S, q) <= 0
                dist2 = (x[0]-q[0])**2+(x[1]-q[1])**2
                g3 = g
            x = foot
    assert x == (0, Q(1, 4)+Q(5, 8*N))
    assert x[1]-L == Q(3, 4*N) and D**2/T > (x[1]-L)**2
    y = (x[0], L)
    assert (0, -1, L) in S and value(S, y) <= 0
    rows = [(0, -1, Q(1, 4))]
    assert 1 <= G  # terminal cost gradient norm
    g = value(rows, x)
    assert g == -Q(5, 8*N)
    total += max(0, g)
    extend(rows)
    foot = (y[0], Q(1, 4))
    assert value(S, foot) <= 0 and y[1] < foot[1]
    directions[T] = -1
    angles = [int(d != directions[1]) for d in directions.values()]  # units of pi
    assert angles == sorted(angles) and angles.index(1)+1 == T
    tau = max(t for t in range(2, T+1) if angles[t-1] <= Q(1, 4))
    assert tau == T-1 and 3 < tau
    # Parallel lines: z_2 and z_3 have identical abscissae.
    v3 = abs(heights[2]-heights[1])
    assert v3 == eps < g3 and g3**2 <= dist2
    harmonic = sum(Q(1, k) for k in range(1, N+1))
    constant = Q(1, 3)+Q(5, 8)+N*N*eps/2
    assert constant == Q(49, 48) and A/2 == Q(7, 24)
    assert total == constant-Q(5, 8*N)+A/2*harmonic
    if N == 4:
        assert total == Q(53, 36) and g3 == Q(31, 768)
    print(f'N={N}, T={T}, CCV={total}, GD={G*D}, v3={v3}, g3={g3}, dist^2={dist2}')
    print('A, ceiling drop times N, cost bound squared, constant, harmonic coefficient:',
          A, N*N*eps+A, Q(3, 4)**2+Q(1, 4), constant, A/2)


print('Definitions 10-11, Theorem 12; Definitions 26-27 (p. 22), 31 (p. 23); Lemma 33 (p. 25)')
for n in (4, 8, 16):
    run(n)
print('OK')
