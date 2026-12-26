from fractions import Fraction as F
from itertools import combinations, product
from math import exp, log
import sympy as s

R = [[[F(2,5), F(1)], [F(3,5), F(0)]],
     [[F(1,2), F(0)], [F(1,2), F(0)]]]
g = [[sum(R[0][a])/2 for a in range(2)],
     [sum(R[1][a][b] for a in range(2))/2 for b in range(2)]]
assert g == [[F(7,10), F(3,10)], [F(1,2), F(0)]]
print('rewards:', R, '; delta: 1/10; log(10m)')
print('g:', g)
assert sum(x*x for row in R[0] for x in row) == F(38,25)
assert sum(x*x for row in R[1] for x in row) == F(1,2)
u = s.Matrix([s.Rational(1,4)]*4)
D = lambda x,y: s.diag(*x)+s.diag(*y)-x*y.T-y*x.T
psd = lambda M: all(s.det(M.extract(I,I)) >= 0 for k in range(1,M.rows+1) for I in combinations(range(M.rows),k))
# Endpoint deviations suffice because each difference covariance is affine in the deviating policy.
for j in (0,2,3):
    q = s.zeros(4,1); q[j] = 1
    assert psd(D(u,u)-D(q,u)/4)
    assert psd(s.eye(4)/4-s.diag(*q)/4)
assert D(u,u) == (s.eye(4)-s.ones(4)/4)/2
print('coverage constants: 1/4, 1/4')
print('squared reward norms:', F(38,25), F(1,2))
# Fixed losses at (0,0) and their separate minima.
fixed_at_output = sum(max(v)-v[0] for v in g)
fixed_minimum = sum(min(max(v)-v[a] for a in (0,1)) for v in g)
assert fixed_at_output == fixed_minimum == 0
# At the equilibrium (1,0), neither unilateral deviation improves reward.
eq_gap = max(R[0][a][0]-R[0][1][0] for a in (0,1)) + max(R[1][1][b]-R[1][1][0] for b in (0,1))
assert eq_gap == 0
print('fixed-loss value and minimum:', fixed_at_output, fixed_minimum, '; equilibrium gap:', eq_gap)
# Fixed loss is g(deviation)-g(action). Its min player exponentially favours action 0.
for T in (1000,10000):
    eta=1/(2*log(T)**4)
    probs=[[1/(1+exp(-eta*float(v[0]-v[1])*t)) for t in range(1,T+1)] for v in g]
    # average joint distribution, not product of marginal averages
    gains=[]
    for action in (0,1):
        gains.append(sum(sum((R[0][action][b]-R[0][a][b])*(p if a==0 else 1-p)*(q if b==0 else 1-q) for a in (0,1) for b in (0,1)) for p,q in zip(*probs))/T)
    gain2=sum((1-q)*F(1,2) for q in probs[1])/T
    gap=max(gains)+gain2
    assert gap > 0
    print('T =',T,'gap about',f'{float(gap):.6f}')
# At the limiting output (0,0): actual gap, gap of the equilibrium (1,0) and fixed-loss excess.
limit = max(R[0][a][0]-R[0][0][0] for a in (0,1)) + max(R[1][0][b]-R[1][0][0] for b in (0,1))
assert limit == F(1,5)
assert all(R[1][a][0]>R[1][a][1] for a in (0,1)) and R[0][1][0]>R[0][0][0]
print('limiting gap:',limit,'; gap at (1,0):',eq_gap,'; fixed-loss excess:',fixed_at_output-fixed_minimum)

# Losses against the current iterates: the two games r = 0, 1 with the common reward theta(r)[feature].
feature = [[0,0,0],[0,1,2]]                 # phi(a,b) is the unit vector with this index, d = 3
cells = list(product((0,1),(0,1,2)))
theta = lambda r: (F(0), F(1,2), F(r))
rew = lambda r,a,b: theta(r)[feature[a][b]]
def gain(r,row,col):                        # joint gains of the deviations to 'row' (player one) and 'col' (player two)
    return {(a,b): rew(r,row,b)+rew(r,a,col)-2*rew(r,a,b) for a,b in cells}
mu = s.Matrix([s.Rational(1,2),s.Rational(1,2),0])   # features of the data: (0,1) and (1,1) with probability 1/2 each
q = s.Matrix([1,0,0])                       # feature of (0,0) and of each unilateral deviation from it
assert all(feature[a][b] == 0 for a,b in ((0,0),(1,0),(0,1),(0,2)))
assert D(mu,mu) == D(q,mu) and psd(s.diag(*mu)-s.diag(*q)/2)
for r in (0,1):
    assert sum(x*x for x in theta(r)) <= 3
    assert all(gain(r,row,col)[0,0] <= 0 for row,col in cells)      # (0,0) is a Nash equilibrium
print('pair of games: C_R = 1, C_P = 1/2, equilibrium (0,0) for r = 0 and r = 1')
g0, g1 = gain(0,1,1), gain(1,1,2)
total = {c: g0[c]+g1[c] for c in cells}
assert total == {(0,0):0, (0,1):1, (0,2):1, (1,0):F(3,2), (1,1):F(1,2), (1,2):F(1,2)}
# Since sigma(0,1) >= sigma(0,0), half of the coefficient of (0,1) can be moved to (0,0).
assert min(total[0,1]/2, *(v for c,v in total.items() if c not in ((0,0),(0,1)))) == F(1,2)
print('coefficients of Gap_0 + Gap_1:', {c: str(v) for c,v in total.items()}, '; lower bound 1/2')
# Hedge (0) and Optimistic Hedge (1) with current losses, for several estimates of the unseen feature.
def run(est, optimistic, T=2000, eta=.05):
    S, last, sig = [[0]*2,[0]*3], [[0]*2,[0]*3], dict.fromkeys(cells,0)
    for _ in range(T):
        w = [[exp(eta*(x+optimistic*y)) for x,y in zip(*z)] for z in zip(S,last)]
        p, c = [[x/sum(v) for x in v] for v in w]
        assert c[1] >= c[0]
        for a,b in cells: sig[a,b] += p[a]*c[b]/T
        last = [[sum(c[b]*est[0][feature[a][b]] for b in (0,1,2)) for a in (0,1)],
                [sum(p[a]*est[1][feature[a][b]] for a in (0,1)) for b in (0,1,2)]]
        S = [[x+y for x,y in zip(*z)] for z in zip(S,last)]
    return sig
def Gap(r,sig):
    dev = [max(sum(v*(rew(r,x,b)-rew(r,a,b)) for (a,b),v in sig.items()) for x in (0,1)),
           max(sum(v*(rew(r,a,y)-rew(r,a,b)) for (a,b),v in sig.items()) for y in (0,1,2))]
    return float(sum(dev))
sums = []
for optimistic in (0,1):
    for x,y in product((-1.7,0,1.7),repeat=2):
        sig = run([(0,.5,x),(0,.5,y)],optimistic)
        assert sig[0,1] >= sig[0,0]
        sums.append(Gap(0,sig)+Gap(1,sig))
assert min(sums) >= .5
print('smallest Gap_0 + Gap_1 in', len(sums), 'runs:', f'{min(sums):.4f}')
print('OK')
