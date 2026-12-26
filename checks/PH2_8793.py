from fractions import Fraction as F
from itertools import product
from math import comb
from sympy import Matrix, eye, ones, zeros

V = range(3)
b, halt = F(4, 5), F(1, 100)
r = 1 - halt
I = eye(3)
P = (ones(3) - I) / 2
W = b * P
K = (I + W)**4
assert 0 < halt < 1 and W == W.T
assert all(W[i,i] == 0 and sum(W.row(i)) == b < 1 for i in V)
assert all(W[i,j] > 0 and P[i,j] == F(1, 2) for i,j in product(V, repeat=2) if i != j)
assert K.is_positive_definite
print('Theorem 3.3, Eq. (9); Appendix A.3, pp. 14-15, Eqs. (15), (18)')
print('b, halt, r:', b, halt, r)


def paths(i, q):
    for j in range(q + 1):
        for tail in product(V, repeat=j):
            path = (i,) + tail
            if any(u == v for u,v in zip(path, tail)):
                continue
            prob = (r / 2)**j * (halt if j < q else 1)
            z = zeros(1, 3)
            load = 1
            for k,u in enumerate(path):
                if k:
                    load *= 2 * W[path[k-1],u] / r
                assert load == (b/r)**k
                z[u] += comb(q,k) * load
            yield prob, z


mse = []
for degree in (1, 2):
    q = 2 // degree
    coeff = [1]
    for _ in range(2 * degree):
        out = [0] * (len(coeff) + q)
        for j,a in enumerate(coeff):
            for k in range(q+1):
                out[j+k] += a * comb(q,k)
        coeff = out
    assert coeff == [comb(4,k) for k in range(5)]
    H = zeros(3)
    C = []
    for i in V:
        rows = list(paths(i,q))
        assert sum(p for p,z in rows) == 1 and all(p > 0 for p,z in rows)
        H[i,:] = sum((p*z for p,z in rows), zeros(1,3))
        C.append(sum((p*z.T*z for p,z in rows), zeros(3)))
    assert H == (I+W)**q
    if degree == 2:
        # First-step alternatives in one walk vs. two independent reverse walks.
        assert all(z[1]*z[2] == 0 for p,z in paths(0,1))
        assert H[1,0]*H[2,0]*C[0][0,0] > 0
    mean = H if degree == 1 else H*H.T
    assert mean*mean.T == K
    if degree == 1:
        D = C
    else:
        # Independent rows of S except when the same row occurs twice.
        G = {(a,c): C[a] if a == c else H.row(a).T*H.row(c)
             for a,c in product(V, repeat=2)}
        D = [Matrix(3,3,lambda a,c: (C[i]*G[a,c].T).trace()) for i in V]
    second = Matrix(3,3,lambda i,j: (D[i]*D[j]).trace())
    mse.append(sum(second) - sum(x*x for x in K))
    print('degree',degree,'MSE',mse[-1],float(mse[-1]))
    print('Eq. (15), vertices 0 and 1:', second[0,1], f'{float(second[0,1]):.5f}')
    if degree == 1:
        first = second
    else:
        assert second[0,1] > first[0,1]
assert mse[1] > mse[0]
print('increase',mse[1]-mse[0])
assert mse[1]/2 < mse[0]
print('OK')
