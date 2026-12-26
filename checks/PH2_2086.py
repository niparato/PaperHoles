from fractions import Fraction as F
from itertools import product

X = (F(1, 3), F(-1, 3))
D = ((1, 0), (0, 1), (1, 1))
C = [tuple(d*x for d, x in zip(mask, X)) for mask in D]
dot = lambda a, b: sum((x*y for x, y in zip(a, b)), F(0))
assert {tuple(int(x*u >= 0) for x in X) for u in (-1, 0, 1)} == set(D)
norms = [dot(c, c) for c in C]
delta = max(abs(1-v) for v in norms)
P = len(C)
cross = max(abs(dot(c, e)) for c in C for e in C)
limit = (1+delta)/(P*(P-1))
assert delta < 1 and all(1-delta <= v <= 1+delta for v in norms)
assert cross <= limit
eta = F(9,20)
assert 0 <= eta <= 1/(1+delta+F(1,P))
etac = 2*P*(1-delta)*(eta-eta**2*(1+delta+F(1,P))/2)
truth = (F(-1), F(-1), F(3))
xstar = sum(truth)
Y = tuple(sum(C[i][j]*truth[i] for i in range(P)) for j in range(2))
assert xstar == 1 and Y == tuple(sum(c[j]*xstar for c in C) for j in range(2))
B = [F(1)]*P
A = [F(4), F(2), F(-1)]
def residual(q):
    return tuple(sum(C[i][j]*(q[i]-xstar) for i in range(P)) for j in range(2))
def loss(q):
    z = residual(q)
    return dot(z,z)/2
q0 = [b*a for b,a in zip(B,A)]
l0 = loss(q0)
grad = [dot(c,residual(q0)) for c in C]
lemma_left = grad[0]**2
lemma_right = 2*(1-delta)*l0
assert lemma_left < lemma_right
for t in range(10):
    q = [b*a for b,a in zip(B,A)]
    a = F(19,20)**(2*t)
    assert q == [3+a,3-a,F(-1)]
    assert all(B) and all(A) and sum(q) == 5
    if t == 1:
        l1 = loss(q)
    if t == 9:
        recovery = (sum(q)-xstar)**2
        bound = (1+delta)/(1-delta)*(1-etac)**(2*t)*(sum(q0)-xstar)**2
    g = [dot(c,residual(q)) for c in C]
    A = [a-eta*gi/b for a,gi,b in zip(A,g,B)]
    qhalf = [b*a for b,a in zip(B,A)]
    ghalf = [dot(c,residual(qhalf)) for c in C]
    B = [b-eta*gi/a for b,gi,a in zip(B,ghalf,A)]
assert l1 > (1-etac)**2*l0
assert recovery > bound
# The recurrence is invariant: residual is (a/3,a/3), and each half-step multiplies a by 19/20.
assert F(1)-eta*F(1,9) == F(19,20)
print('n=2 d=c=r=1 P=3; X=(1/3,-1/3); norms', norms)
print('delta',delta,'cross',cross,'limit',limit,'eta',eta,'eta_c',etac)
print('L0',l0,'L1',l1,'loss bound',(1-etac)**2*l0)
print('Lemma 6:',lemma_left,lemma_right)
print('t=9 recovery',recovery,'bound 16*17*(17/20)^18 =',float(bound), 'about 14.5918')

# ---- The examples in the paragraph on the repair ----
# C_1 + C_2 = C_3, so the map (q_i) -> sum_i C_i q_i sends (w,w,-w) to 0.
assert [x+y for x,y in zip(C[0],C[1])] == list(C[2])
rate = lambda P, delta, eta: 2*P*(1-delta)*(eta-eta**2*(1+delta+F(1,P))/2)   # eta_c
assert rate(P,delta,eta) == etac

def run(X, masks, Xs, B, A, eta, steps):
    """Losses (49) along the update (51) for r=1, and the last products q_i. B[i] is a column, A[i] is a row."""
    n, d, c = range(len(X)), range(len(Xs)), range(len(Xs[0]))
    def res():      # sum_i C_i (B_i A_i - X*) at the current A, B
        return [[sum((m[k]*X[k][j]*(b[j]*a[l]-Xs[j][l]) for m,b,a in zip(masks,B,A) for j in d), F(0)) for l in c] for k in n]
    def blocks():   # C_i^T times the residual, for every i
        R = res()
        return [[[sum((m[k]*X[k][j]*R[k][l] for k in n), F(0)) for l in c] for j in d] for m in masks]
    value = lambda: sum(v*v for row in res() for v in row)/2
    losses = [value()]
    for _ in range(steps):
        A = [[a[l]-eta*sum(b[j]*g[j][l] for j in d)/dot(b,b) for l in c] for a,b,g in zip(A,B,blocks())]
        B = [[b[j]-eta*sum(g[j][l]*a[l] for l in c)/dot(a,a) for j in d] for a,b,g in zip(A,B,blocks())]
        losses.append(value())
    return losses, [[[b[j]*a[l] for l in c] for j in d] for b,a in zip(B,A)]

assert run([[x] for x in X], D, [[xstar]], [[F(1)]]*3, [[F(4)],[F(2)],[F(-1)]], eta, 1)[0] == [l0,l1]

# X=(1,-1)^T without the pattern of u=0, and X*=1. C_1 and C_2 are orthonormal: the map is an isometry, delta=0,
# and every half-step multiplies every q_i - X* by 1-eta.
X2, D2, Xs2, ones = [[F(1)],[F(-1)]], D[:2], [[F(1)]], [[F(1)]]*2
C2 = [[m[k]*X2[k][0] for k in range(2)] for m in D2]
assert [[dot(u,v) for v in C2] for u in C2] == [[1,0],[0,1]]
eta2 = F(1,3)
assert eta2 <= 1/(1+F(1,2)) and rate(2,0,eta2) == 1
for start in ((2,3), (F(1,2),5), (4,F(-7,3))):
    (l20,l21), _ = run(X2, D2, Xs2, ones, [[F(v)] for v in start], eta2, 1)
    assert l20 > 0 and l21/l20 == (1-eta2)**4 == F(16,81)
print('X=(1,-1): P 2 delta 0 eta',eta2,'eta_c',rate(2,0,eta2),'L1/L0',l21/l20)
# All q_i = X*: the loss is 0 and stays 0, and the sum of the q_i is P X*.
l4, q = run(X2, D2, Xs2, ones, ones, eta2, 3)
assert l4 == [0]*4 and sum(m[0][0] for m in q) == 2

# r=1, d=c=2, rows +-e_1/9 and +-e_2/9. The pattern of u depends only on the signs of u_1 and u_2.
s = F(1,9)
X3 = [(s,0),(-s,0),(0,s),(0,-s)]
pattern = lambda u: tuple(int(dot(x,u) >= 0) for x in X3)
D3 = sorted({pattern(u) for u in product((-1,0,1), repeat=2)})
P3 = len(D3)
assert all([x+y for x,y in zip(pattern((a,b)),pattern((-a,-b)))] == list(pattern((0,0))) for a,b in product((-1,1), repeat=2))
gram = lambda m, w, i, j: sum((m[k]*w[k]*X3[k][i]*X3[k][j] for k in range(4)), F(0))   # entry (i,j) of C_m^T C_w
assert all(gram(m,w,0,1) == 0 for m in D3 for w in D3)                                # all C_i^T C_j are diagonal
delta3 = max(abs(1-gram(m,m,j,j)) for m in D3 for j in (0,1))
cross3, limit3 = max(gram(m,w,j,j) for m in D3 for w in D3 for j in (0,1)), (1+delta3)/(P3*(P3-1))
assert P3 == 9 and delta3 == F(80,81) and cross3 <= limit3
top = 1/(1+delta3+F(1,P3))
floor = sum(sum(m[k] for m in D3)**2*X3[k][0]**2 for k in range(4))/2                 # ||sum_i C_i X*||^2/2
assert floor == F(4,9)
e2 = [F(0),F(1)]
for eta3 in (top, top/2, F(1,50)):
    l3, q = run(X3, D3, [[F(1),F(0)],[F(0),F(0)]], [e2]*P3, [e2]*P3, eta3, 8)
    # the entries of q_i outside e_2 e_2^T stay 0, so the part ||sum_i C_i X*||^2/2 of the loss never changes
    assert all(m[0] == [0,0] and m[1][0] == 0 and m[1][1] != 0 for m in q) and min(l3) >= floor
    print('rows +-e1/9, +-e2/9: P',P3,'delta',delta3,'cross',cross3,'limit',limit3,'eta',eta3,
          'loss',float(l3[0]),'->',float(l3[-1]),'never below',floor)
print('OK')
