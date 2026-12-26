from fractions import Fraction

print('Theorem 13 (p. 13), Section 3.3')
for m in (5, 10, 12):
    k = 2**m
    n = k*k
    f = 1
    beta = Fraction(f, k)
    phi = (n**4 - 1).bit_length()
    ids = range(1, k+1)
    faulty = set()
    assert len(set(ids)) == k and len(faulty) <= beta*k == f
    assert 0 < beta < Fraction(1, 2) and beta*n == k and f*n == n
    assert phi == 8*m and m + 2*m + 1 <= phi  # sender, index, bit

    contents = sum(2**length for length in range(phi+1))
    A = 2*n + k*2**(phi+1)
    assert 2*n + (k-1)*contents <= A
    b = A.bit_length()  # ceil(log2(A+1)), including the padding symbol
    assert 2**(b-1) < A+1 <= 2**b and b == 9*m+2
    r = n//(2*b)
    assert r > 0 and 2*b*r <= n < 2*b*(r+1)
    # Padded histories for all peers together bound the union of bad inputs.
    assert (A+1)**r <= 2**(n//2) and k*2**(n//2) < 2**n
    committee = 2*f+1
    assert committee <= k and committee-f >= f+1
    sends = n*committee*(len(ids)-1)
    assert sends == 3*n*(k-1) <= 3*k*f*n
    print(f'{m=} {k=} {n=} {beta=} {phi=} {A=} {b=} {r=} {sends=}')
    if m >= 10:
        # Compare with one unit of each budget; divergence is proved in the text.
        lower = k*(r-beta*n)
        assert lower > f*n
        print(f'Q <= {beta*n}: M >= {lower} > {f*n}')
print('OK')
