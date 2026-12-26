from fractions import Fraction as F


def triangle(m):
    return m * (m + 1) // 2


def check(t):
    d = k = a = 1
    xi, eps = F(1, 16), F(1, 2**t)
    n = 2**(10*t)
    delta_grid = n*n
    h, rem = divmod(n-1, 3)
    assert not rem and 1 <= k <= n and d == 1
    assert 0 < xi <= 1 and 0 < eps <= 1
    # Consecutive integer intervals: slope one and equal lengths certify
    # the bijection, all distances and the minimum-subtraction repair.
    costs = []
    for shift in (0, h):
        lo, hi = 1 + shift, n + shift
        assert 1 <= lo < hi <= delta_grid and hi + delta_grid <= 2*delta_grid
        assert (lo-lo, hi-lo) == (0, n-1)
        slope = F(hi-lo, n-1)
        assert 1-xi <= slope <= 1+xi and slope == 1
        median = (lo+hi)//2
        costs.append(triangle(median-lo) + triangle(hi-median))
    opt = costs[0]
    assert opt == costs[1] == n*n//4
    D = (2*delta_grid).bit_length()-1
    y = (a/eps).numerator.bit_length()-1
    assert 2**D == 2*delta_grid and D == 20*t+1
    assert 2**y == a/eps and y == t
    factor = 4**(2*d+1)
    threshold = eps**(2*d+2)*opt/(a*D*factor)  # d=1
    assert threshold == F(2**(16*t-8), D)
    assert 4**(t+1) < threshold < 4**(8*t)
    for scale in (2, 3, 4):
        scaled = (scale*eps)**(2*d+2)*opt/(scale*D*factor)
        assert scaled == scale**3*threshold and scale*eps <= 1
        assert 4**(t+1) < scaled < 4**(8*t)
    i = next(b for b in range(D, -1, -1) if 2**b < threshold/2**b)
    assert t < i < 8*t and 4**i < threshold <= 4**(i+1)
    assert all(2**(i+1) >= threshold/2**b for b in range(i+1, D+1))
    upper = (1+xi)*n/y
    assert upper == F(17*n, 16*t)
    offsets = set()
    for j in range(D-y, D+1):
        pivots = range(j, y-1, -y)
        ell = min(b for b in pivots if b >= i)
        offsets.add(ell-i)
        L = 2**ell
        assert i <= ell < i+y and L <= 2**(9*t) and n % L == 0
        # Each destination block extends by at most L-1 points;
        # completing a parent takes at most another 2^(i+1)-1.
        assert L-1 + 2**(i+1)-1 <= 4*L
        retained = n-2*4*L-2*L
        assert retained == n-10*L and retained % L == 0
        s = h % L
        assert 3*s in (L-1, 2*L-1)
        pieces = (L-s, s)
        missed = L-max(pieces)
        assert missed >= L//4
        assert retained//L*missed >= retained//4 > F(n, 5) > upper
        if ell-i == 3:
            # Translate local indices 0,...,L-1. Test both endpoints of
            # each leaf against every pivot at or above ell.
            width = 2**i
            cut = [x for x in range(0, L, width)
                   if any((x+s)//2**b != (x+s+width-1)//2**b
                          for b in pivots if b >= ell)]
            assert len(cut)*width == L//8 < missed
            # Choose the first source point on either side as representative.
            # Even if its destination keeps it, all other-side pairs differ.
            for rep in (0, L-s):
                dest = (rep+s)//L
                changed = sum(size for idx, size in enumerate(pieces) if idx != dest)
                assert changed >= L//4 > len(cut)*width
                difference = 0
                for point, size in zip((0, L-s), pieces):
                    image = point+s
                    target = rep+s if image//L == dest else image
                    difference += size*len({(image, rep+s)} ^ {(image, target)})
                assert difference == 2*changed
            if t == 8:
                print('L, pieces, cut points, minimum changes:', L, pieces, width, missed)
    assert offsets == set(range(t))
    print('t, D, i, n/5, Lemma 3.6 upper:', t, D, i, F(n, 5), upper)
    if t == 8:
        print('Theorem 3.1 p. 5; Definitions 2.1, 2.3 p. 4; Lemma 3.2; Lemma 3.6 p. 7')
        print('xi =', xi, '1+xi =', 1+xi, 'delta denominator factor =', factor)
        print('n = 2^(10t), D = 20t+1, threshold = 2^(16t-8)/D, upper = 17n/(16t)')


for t in (8, 9, 16, 32, 64):
    check(t)
print('OK')
