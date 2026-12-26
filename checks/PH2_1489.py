from fractions import Fraction as F
from math import prod, comb

def parameters(k):
    H = 3*k
    return 2**k, H, H*(k+1), H+k*k, 4*(H+k**3)+2*(k+1)

def polynomial(factors):
    c = [F(1)]
    for a,b in factors:
        v = [F(0)]*(len(c)+1)
        for i,x in enumerate(c):
            v[i] += a*x
            v[i+1] += b*x
        c = v
    return c

def lift(c,S,X):
    k = len(X)
    return sum(v*prod(X[b] if (e>>b)&1 else S for b in range(k))
               for e,v in enumerate(c))

def trajectory(k,a,s,r):
    B,H,d,p,degree = parameters(k)
    eta = 1+F(2*a+1,2*B**k)
    L = 2*B**k
    Q = [polynomial([(L*j,-L*B) for j in range(1,B) if j%(2**b)==0])
         for b in range(k)]
    S = [F(0)]*H
    X = [[F(0)]*k for _ in range(H)]
    S[0],X[0][0] = F(1),F(-1)  # Algorithm 1 line 1
    for i in range(1,H+1):  # line 2
        G = 2*X[0][0]+1
        A = [2*y-1 for y in S[1:]]
        D = {(l,b):1+2*lift(Q[b],S[l],X[l])
             for l in range(k-1,2*k-1) for b in range(k)}
        boundaries = [G]+A+list(D.values())
        assert len(boundaries)==p and min(map(abs,boundaries))>=1
        W = prod(boundaries)**2
        # At T=0 the exact gradient of (1-W*T)^2/2 is -W*grad(T).
        if G<0:
            assert X[0][0]+1==0 and W==1
            X[0][0] += eta*W  # line 5
            continue
        l = max([0]+[j for j in range(1,H) if A[j-1]>0])
        assert l==i-2 and S[l+1]==0 and not any(X[l+1])
        v = [F(0)]*k
        c = F(1)
        if l<k-1:
            c = S[l]**2
            for b in range(l+1):
                v[b] = S[l]*X[l][b]
            v[l+1] = X[l][l]**2
        elif l<k+s-2:
            j = sum(2**b for b in range(k) if D[l,b]<0)
            c = S[l]**k
            for b in range(k):
                v[b] = lift(polynomial([(-j,B)]*(2**b)),S[l],X[l])
        elif l==k+s-2 and D[l,r]<0:
            c = F(0)
        norm2 = W**2*(c*c+sum(y*y for y in v))
        if norm2<F(1,4):  # lines 3 and 4
            return i
        assert norm2>=1
        S[l+1] = eta*W*c  # line 5
        X[l+1] = [eta*W*y for y in v]
    return H

k = 2
B,H,d,p,D = parameters(k)
rows = [[trajectory(k,a,s,r) for s in range(1,k+1) for r in range(k)] for a in range(B**k)]
expected = [[k+s if (a >> (k*(k-s)+r)) & 1 else H for s in range(1,k+1) for r in range(k)] for a in range(B**k)]
assert rows == expected and len({tuple(row) for row in rows}) == 2**(k*k)
print('k=2: B=4 H=6 d=18 p=10 Delta=62; 16 step sizes, 64 trajectories')
print('epsilon=1/16 delta=1/64; probability >= 1/32; error >= 1/(4 sqrt(8)) > 1/16')
assert F(1,128) > F(1,256) and F(1,32) > F(1,64)
# Compute the binomial marginal's absolute deviation and the variance
# bound for the small instance.
for m in range(1, k**4+1):
    n=k*k
    ev = n*sum(F(comb(m,j)*3**(m-j),4**m)*abs(F(j,m)-F(1,n)) for j in range(m+1))
    if m >= n//2:
        assert ev*ev >= F(n,8*m)
    else:
        assert F(2*(n-m),n) >= 1
    # Cauchy-Schwarz and the multinomial variance bound E V^2 <= n/m.
    variance_sum = n*F(m*(n-1), n*n)/m**2
    assert n*variance_sum <= F(n,m)
# Proof's claimed interval count at i=2k versus alternation at the grid points.
k=256
B,H,d,p,D=parameters(k)
# At i=2k the paper bounds the number of low-gradient intervals by a
# polynomial-piece count times the maximum number of roots per piece.
pieces=(2*p*d*D)**(2*k-1)
degree=2*D**(2*k-1)
# Alternation forces B**k/2 low-gradient components on any extension.
assert B**k//2 > pieces*(degree+1)
print(f'k=256: B^k/2 = 2^{k*k-1}; piece-and-degree bound = ({2*p*d*D})^{2*k-1} * (2*{D}^{2*k-1}+1)')
print(f'Their exact integer bit lengths are { (B**k//2).bit_length() } and { (pieces*(degree+1)).bit_length() }, respectively')
print('OK')
