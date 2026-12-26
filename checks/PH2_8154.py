from fractions import Fraction as F
from math import ceil, comb

atoms = {'S': 'ab', 'T': 'ac'}
cover = dict(a=1, b=0, c=0)
assert len(atoms) == 2 and set(''.join(atoms.values())) == set(cover)
assert all(len(edge) == 2 and sum(cover[x] for x in edge) >= 1
           for edge in atoms.values()) and min(cover.values()) >= 0
v = sum(cover.values())
assert v == 1
print('Theorems 1, 3, 5, 11, 24, 26; pp. 5, 6, 10, 15, 16')
for k in (1, 2, 7, 8):
    logn = 4*k
    n = 2**logn
    p = 2**(6*k)
    N = n**2
    m = N//2
    w = 1
    sources = {'S': 1, 'T': 2}
    assert len(set(sources.values())) == len(atoms) and max(sources.values()) <= p
    assert p**2 == n**3 and p > n and w > 0 and 0 < m < N
    theta = F(m, N)
    assert theta == F(1, 2)
    norm = p*w**v  # v = 1
    B = F(m*logn, norm)
    assert B == 2**(2*k)*logn//2 and B.denominator == 1
    B = int(B)
    # Equation (1): extreme packings of u_S + u_T <= 1.
    L = F(m, p)
    terms = [p*(L*w/m)**(s+t) for s,t in [(0,0), (1,0), (0,1)]]
    assert min(terms) == 1 and L*logn == B
    sides = {x: n*F(w, norm)**e for x,e in cover.items()}
    assert sides['a'] < 1 and sides['a']**2 == F(1,n)
    projection = sides['a']*sides['b']
    assert projection == F(N,p) < n == sides['b'] == sides['c']
    D = 2*B + 4*logn + 8
    strings = (1 << (B+1))-1
    assert strings**2 < 1 << (2*B+2)
    # The probability is zero for D > m. Otherwise bound each factor.
    if D <= m:
        assert all(2*(m-i) <= N-i for i in range(D))
        if k <= 2:
            assert F(comb(m,D), comb(N,D)) <= F(1,2**D)
    exceptional = F(2*p*strings**2, 2**D)
    assert exceptional < F(p,32*n**4)
    maximum = n**len(cover)
    mean = maximum*theta**len(atoms)
    threshold = maximum//8
    prob = (mean-threshold)/(maximum-threshold)
    assert mean == maximum//4 and prob == F(1,7) > exceptional
    cap = p*D**2 + len(sources)*n*D
    print(f'{n=} {p=} {m=} {B=} {D=} side={sides["a"]} projection={projection} {mean=} {prob=} {cap=} {threshold=}')
    if k >= 7:
        assert cap < threshold

# p <= n: drop the machines with w_c**v < ||w||_v**v/(2p). Compare v-th powers to stay exact.
for n, weights in ((64, [1]*64), (64, [10**9]+[1]*63),
                   (81, [c*c for c in range(1, 82)]), (17, [4]*2+[3]+[2]*3+[1]*11)):
    p = len(weights)
    assert p <= n
    for cov in ((1,0,0), (0,1,1), (1,1,1), (2,0,1)):
        v = sum(cov)
        total = sum(x**v for x in weights)
        kept = [x for x in weights if 2*p*x**v >= total]
        rest = sum(x**v for x in kept)
        assert rest <= total < 2*rest <= 2**v*rest
        sides = {n**v*F(x**v, rest)**e for x in kept for e in cov}  # v-th powers of the sides
        assert min(sides) >= F(1, 2**v)
        for s in sides:
            up = 1
            while up**v < s:
                up *= 2
            assert up**v <= 2**v*s
        print(f'repair: {n=} {p=} cover={cov} kept={len(kept)} shortest side={float(min(sides))**(1/v):.3f}')
assert all(ceil(F(j, 16)) <= 2*F(j, 16) for j in range(16, 4097))  # integers in a side >= 1
print('OK')
