from itertools import product
from math import comb, e, log, sqrt
from sympy import Matrix, Rational as Q, eye, symbols, cancel, diff

w, u = symbols('w u', real=True)
h = 4*w**2/(1+w**2)**2
assert cancel(1-h-((1-w**2)/(1+w**2))**2) == 0
assert h.subs(w, 0) == 0 and h.subs(w, 1) == 1
m, eps, L, delta = Q(1,2), Q(1,1024), 1, Q(1,8)
assert 0 < eps < m and 0 < delta < 1
I = range(8)
base = eye(8)
cols = []
for i in I:
    r = (1 + int(i >= 4)*u)/256
    v = base[:, i]
    if i % 2:
        v = ((1-r**2)*base[:, i-1] + 2*r*v)/(1+r**2)
    assert cancel(v.dot(v)) == 1
    assert v.subs(u,h).diff(w).subs(w,0).is_zero_matrix
    cols.append(v)
S = Matrix.hstack(*cols)
S = (S.T*S).applyfunc(cancel)
# A single nonconstant score, decreasing on [0,1].
gap = cancel(1-S[4,5])
assert cancel(gap-2*(1+u)**2/(256**2+(1+u)**2)) == 0
assert cancel(diff(gap,u)-4*256**2*(1+u)/(256**2+(1+u)**2)**2) == 0
t0, t1 = [gap.subs(u,a) for a in (0,1)]
assert 0 < t0 < t1 < eps < 1
for i,j in product(I, repeat=2):
    target = 1 if i == j else 0
    if j == i^1:
        target = 1-(gap if i>=4 else t0)
    assert cancel(S[i,j]-target) == 0
attention = Q(1, 2)
modulated = attention*(1+abs(attention-attention))
assert modulated > 0 and modulated.diff(w) == 0
risks = []
uniform_risks = []
for a in (0,1):
    s = S.subs(u,a)
    for i,j,k,l in product(I, repeat=4):
        assert abs(s[i,j]-s[k,l]) <= L*sqrt(2)*((i!=k)+(j!=l))
    triples = [[max(0,m+s[i,j]-s[i,i]) for j in I] for i in I]
    uniform_risks.append([sum(row[j] for i,row in enumerate(triples) for j in I
                              if not exclude or j != i)/(len(I)*(len(I)-exclude))
                          for exclude in (0,1)])
    losses = []
    ghost = 0
    for i in I:
        near = {j for j in I if abs(s[i,j]-s[i,i]) <= eps}
        rho = Q(len(near),len(I))
        assert 0 < rho < 1 and rho == Q(1,4)
        assert near-{i} == {i^1}
        rho_other = Q(len(near-{i}),len(I)-1)
        assert rho_other == Q(1,7) < rho
        possible = [max(0,m+s[i,j]-s[i,i]) for j in near-{i}]
        ghost = max(ghost, max(possible)-min(possible))
        losses.append(possible[0])
    if a == 0:
        initial = losses
    else:
        # Every type occurs at least once on the coverage event.
        gains = [x-y for x,y in zip(initial,losses)]
        assert min(gains) >= 0 and sum(gains) > 0
    risks.append(sum(losses)/len(I))
# All varying losses coincide, so one threshold can be shattered, not two.
assert len(set(losses)) == 2 and min(losses)>0
d = 1
excess = risks[0]-risks[1]
D = t1-t0
assert excess == D/2
marginal, other = [x-y for x,y in zip(*uniform_risks)]
assert marginal == D/16 and other == D/14 and marginal < other < excess
print('uniform gaps (Delta/16, Delta/14)', marginal, other, 'rho excluding self',rho_other)
print('256, epsilon',eps,'rho',rho,'gaps',t0,t1,'Delta',D)
print('risks',*risks,'excess',excess)
power = 48
n = 2**power+1
b = float(m-eps)
q = float(1-rho)
def bounds(n, L, delta):
    A = d*log(4*e/b)+log(4/float(delta))
    return 128*L**2*A/(q*b)**2, 16*L*b/q*sqrt(A/n)+32*L**2/(q*n)

minimum, bound = bounds(n, L, delta)
assert n >= minimum and marginal > bound
print('2^',power,'+1 =',n,'(13) 128:',f'{minimum:.1f}','(14) 16, 32:',f'{bound:.11f}')
print('difference',f'{float(excess)-bound:.10f}')
# Union bound on absence from just the first 64 draws.
k = 64
coverage = 1-8*Q(7,8)**k
assert n >= k and coverage > Q(998,1000) > delta
print(k, float(coverage), '> 0.998')
# (17): empirical risk at w=1 with j anchors in the second half.
def empirical(j):
    return ((n-j)*max(losses)+j*min(losses))/n

nearest = min(abs(empirical(j)-risks[1]) for j in (n//2,n//2+1))
t = D/(4*n)
assert n%2 and nearest == D/(2*n)
lhs = int(bool(nearest > t))
rhs = 2*int(bool(ghost > t/2))
assert lhs > rhs
print('p. 22 (17)',lhs,'>',rhs,'p. 24, p. 25')
# Scale only the inputs. The least nonzero input distance scales with them.
scale = 2**24
small_L = Q(1,scale)
inputs = scale*base
assert min((inputs[:,i]-inputs[:,j]).norm() for i,j in product(I,repeat=2)
           if i!=j)*small_L >= 1
N, confidence = 16, Q(1,2**18)
fixed = range(4)
for i in fixed:
    assert i^1 in fixed
    assert all(not S[i,j].has(u) for j in I)
# All four fixed types occur, and no others.
p = sum((-1)**j*comb(4,j)*Q(4-j,8)**N for j in range(5))
minimum, bound = bounds(N, float(small_L), confidence)
assert 0 < confidence < p < 1 and minimum < 1 <= N and bound < marginal
print('scale 2^24',scale,'L',small_L,'n',N,'delta 2^-18',confidence)
print('event',p,f'{float(p):.8f}', '(13)',minimum,'(14)',f'{bound:.9f}')
print('OK')
