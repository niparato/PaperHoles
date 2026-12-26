from fractions import Fraction as F

N, S, b = 16, 512, F(3, 5)
m = [0] + [2**(j-1) for j in range(1, N+1)]
k = sum(m)
p = [F(28, 5*S*S)] + [F(7*2**(i-1), 5*S*S) for i in range(1, N+2)]
pu = F(1, S*S)
pomega = 1 - sum(p) - k*pu
assert all(x > 0 for x in p+[pu, pomega])
assert S*S == 4*2**N and k == 2**N-1
assert pomega == F(2**N-16, 5*S*S)

def dot(x, y):
    return sum((w*a*z for w, a, z in zip(p, x, y)), F(0))
def sub(x, y):
    return tuple(a-z for a,z in zip(x,y))
def scale(a, x):
    return tuple(a*z for z in x)

v = [tuple(b**i * (1 if t == 0 or t == i+1 else 2 if 1 <= t <= i else 0) for t in range(N+2)) for i in range(N+1)]
y = v[0]
tau = F(6, S)
c = [None] + [F(7,5*S)*b**(j-1) for j in range(1,N+2)]
d = [None] + [sub(v[j-1],v[j]) for j in range(1,N+1)]
A = [None] + [scale(1/(m[j]*c[j]),d[j]) for j in range(1,N+1)]
g0 = scale(1/tau,y)
z = scale(c[N]/dot(v[N],v[N]),v[N])
assert dot(g0,g0) == F(7,36)
assert 0 < dot(z,z) <= 1
for j in range(1,N+1):
    assert dot(v[j],d[j]) == 0
    assert dot(d[j],d[j]) == m[j]*c[j]**2
    assert dot(A[j],A[j]) == F(1,m[j])
    assert dot(A[j],A[j]) + 1-F(1,m[j]) == 1
    if m[j] > 1:
        assert dot(A[j],A[j])-F(1,m[j]) == 0
    assert dot(v[j-1],A[j]) == c[j] and dot(v[j],A[j]) == 0
    # At each endpoint of this group, all atoms outside it have correlation <= c_j.
    for i in (j-1,j):
        assert abs(dot(v[i],g0)) <= c[j]
        assert abs(dot(v[i],z)) <= c[j]
        for h in range(1,N+1):
            if h != j:
                assert abs(dot(v[i],A[h])) <= c[j]
    assert dot(v[j],v[j]) == F(7,S*S)*F(18,25)**j
for i, r in enumerate(v):
    factor = 5*S/b**i
    assert factor*dot(r,g0) == (7 if i else F(35,6))
    if i < N:
        assert factor*dot(r,z) == F(7,2**(N-i-1))
    else:
        assert dot(r,z) == c[N]
    for j in range(1,N+1):
        expected = (-6 if j<i else 0 if j==i else 7 if j==i+1 else F(12,2**(j-i-1)))
        assert factor*dot(r,A[j]) == expected
# Dual certificate for the atomic norm: all correlations with v_1 are <= c_2.
assert abs(dot(v[1],g0)) <= c[2] and abs(dot(v[1],z)) <= c[2]
assert all(abs(dot(v[1],A[j])) <= c[2] for j in range(1,N+1))
assert dot(v[1],y) == tau*c[2]
E = dot(v[N],v[N]); bound = 8*tau**2/k
assert E > bound
decay = 2*b*b
assert 2*decay > 1 > decay > 0
assert k*E/tau**2 == dot(g0,g0)*((2*decay)**N-decay**N)
print('Scaled correlations: 35/6, 12*2^(i+1-j)')
print('Normalized gap: %s * ((%s)^N - (%s)^N)' % (dot(g0,g0),2*decay,decay))
r = v[15]; f = sub(y,r); gap = dot(r,r); M = c[16]
false_rhs = 2*tau*M + 2*dot(r,f)
assert gap > false_rhs
print('Theorem 10, Lemma 19, p. 10 and p. 24')
print(f'N={N}, S={S}, k={k}, tau*={tau}')
print('P(0)=28/(5S^2); P(i)=7*2^(i-1)/(5S^2)')
print('v_15, c_16; 18/25')
print('P(omega)=(2^N-16)/(5S^2) =', pomega)
print('E_k=7(18/25)^16/512^2 = about %.11g' % float(E))
print('bound=8(3/256)^2/65535 = about %.11g' % float(bound))
print('ratio = about %.11g' % float(E/bound))
print('t=32767: gap about %.11g, false second bound about %.11g' % (float(gap),float(false_rhs)))
print('OK')
