from sympy import Matrix, Rational as Q, diag, eye, floor, ones, sqrt, zeros

m = 6
r = 2*m
E, L = eye(r)[:, :m], eye(r)[:, m:]
H = eye(m) - 2*ones(m)/m
assert H.T*H == eye(m) and all(H)
t = [Q(i, m+1) for i in range(1, m+1)]
a = diag(*[(1-x*x)/(1+x*x) for x in t])
b = diag(*[2*x/(1+x*x) for x in t])
assert a*a+b*b == eye(m) and len({b[i,i]/a[i,i] for i in range(m)}) == m
frames = [(E,L), (E+L,E-L), (E*a+L*b,L*a-E*b), (E+L*H,E-L*H)]
spacing = 10
D = Matrix.hstack(*(s*pair[side] for side in range(2) for pair in frames for s in (1,-1)))
n = D.cols//2
T = Matrix.hstack(*(spacing*g*E[:,0]*ones(1,r) for _ in range(2) for g in range(1,5)))
scale = (D*D.T)[0,0]
assert D*D.T == scale*eye(r) and T*D.T == zeros(r)
P = eye(2*n)-D.T*D/scale
assert P == P.T == P*P
Z = (D+T).col_join(P)
assert Z*D.T/scale == eye(Z.rows)[:,:r]
# Recover Pc from the bottom and then D c from the top of Zc.
left = (D.T/scale).row_join(eye(2*n)-D.T*T/scale)
assert left*Z == eye(2*n)
J = diag(eye(n),-eye(n))
W = Z*J
G = W.T*W
assert J*left*W == eye(2*n) and G == J*Z.T*Z*J

pi = diag(*[ones(r) for _ in frames])/(n*r)
assert min(pi) >= 0 and pi*ones(n,1) == pi.T*ones(n,1) == ones(n,1)/n
B = Matrix.vstack((eye(n)/n).row_join(-pi), (-pi.T).row_join(eye(n)/n))
# Symmetric diagonal dominance gives the spectral bounds.
assert B == B.T and B*ones(2*n,1) == zeros(2*n,1)
assert all(B[i,i] == Q(1,n) and sum(abs(x) for x in B.row(i)) == Q(2,n) for i in range(2*n))
upper = scale/n
assert Z*B*Z.T == diag(upper*eye(r), P*B*P) and Q(2,n) < upper
S = diag(eye(r)/r,zeros(2*n))
assert S.trace() == 1 and S.is_diagonal() and min(S.diagonal()) >= 0
R = Z.T*S*Z
cost = Matrix(n,n,lambda i,j: R[i,i]+R[n+j,n+j]-2*R[i,n+j])
mins = [min(cost.row(i)) for i in range(n)]
assert all((cost[i,j] == mins[i]) == (pi[i,j] > 0) for i in range(n) for j in range(n))
assert sum(mins)/n == sum(cost.multiply_elementwise(pi)) == upper
binding = sum(1 for x in pi if x > 0)
assert binding == n*r > n

# Each signed swap gives a linear equation in the symmetric top block.
rows = []
for g,(U,V) in enumerate(frames):
    assert U.T*V == zeros(m)
    for i in range(m):
        for j in range(m):
            x,y = g*r+i,g*r+j
            def outer(p,q):
                w = Z[:r,p]-Z[:r,n+q]
                return w*w.T
            diff = outer(x,y)+outer(x+m,y+m)-outer(x+m,y)-outer(x,y+m)
            u,v = U[:,i],V[:,j]
            assert diff == -4*(u*v.T+v*u.T) and diff.trace() == 0
            rows.append([diff[p,q]*(1 if p == q else 2) for p in range(r) for q in range(p,r)])
assert Matrix(rows).rank() == r*(r+1)//2-1
k = 1+floor(sqrt(2*n+Q(9,4))-Q(3,2))
rank = S.rank()
assert rank == r > k
print('Theorems 4.5 and 4.6; (10), (25), pp. 21, 22, 23')
print('m, r, n, spacing, scale:', m,r,n,spacing,scale)
print('group costs:', mins[::r], 'optimum:',upper)
print('binding:',binding,'vs',n,'rank:',rank,'vs',k,'excess:',rank-k)
print('OK')
