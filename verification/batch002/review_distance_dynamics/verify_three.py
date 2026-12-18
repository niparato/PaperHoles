from fractions import Fraction as Q
from math import sqrt, tanh
import json


def wasserstein_power(xs, ps, ys, qs, p):
    ps, qs = list(ps), list(qs)
    i = j = 0
    ans = Q(0)
    while i < len(ps) and j < len(qs):
        mass = min(ps[i], qs[j])
        ans += mass * abs(xs[i] - ys[j]) ** p
        ps[i] -= mass
        qs[j] -= mass
        if ps[i] == 0:
            i += 1
        if qs[j] == 0:
            j += 1
    assert sum(ps) == sum(qs) == 0
    return ans


def mm(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(2))
             for j in range(2)] for i in range(2)]


def mp(A, n):
    R = [[Q(i == j) for j in range(2)] for i in range(2)]
    for _ in range(n):
        R = mm(R, A)
    return R


out = {}
# PH1_158: ordered trajectory support, target support {0,1,20}.
xs = list(map(Q, [0, 1, 2])) + [Q(5, 2), Q(18), Q(20)]
before = [Q(1, 6)] * 6
after = [Q(n, 38) for n in [9, 9, 5, 5, 1, 9]]
passing = [Q(0), Q(1), Q(20)]
distances = [min(abs(x-y) for y in passing) for x in xs]
weights = [9, 9, 5, 5, 1, 9]
assert all(not (distances[i] <= distances[j]) or weights[i] >= weights[j]
           for i in range(6) for j in range(6))
assert sum(weights[i] for i in [0, 1, 4]) == 19
assert sum(weights[i] for i in [2, 3, 5]) == 19
res = {}
for name, ps in [('before', before), ('after', after)]:
    # All admissible targets put mass 1/2 at 20; only the split of
    # the first 1/2 between 0 and 1 can vary. In quantile coupling,
    # assigning source 0 to 0 and every source >=1 to 1 is optimal
    # within that first half, simultaneously for p=1 and p=2.
    target = [ps[0], Q(1, 2)-ps[0], Q(1, 2)]
    res[name] = {'target_masses': target,
                 'W1': wasserstein_power(xs, ps, passing, target, 1),
                 'W2_squared': wasserstein_power(xs, ps, passing, target, 2),
                 'E_distance': sum(p*d for p,d in zip(ps, distances))}
assert res['before']['W1'] == Q(41,12)
assert res['after']['W1'] == Q(325,76)
assert res['before']['W2_squared'] == Q(415,8)
assert res['after']['W2_squared'] == Q(11329,152)
out['PH1_158'] = res

# PH1_178: compute the actual matrix polynomial using rational arithmetic.
H = [[Q(7,25),Q(24,25)],[-Q(24,25),Q(7,25)]]
HT = list(map(list, zip(*H)))
I = [[Q(1),Q(0)],[Q(0),Q(1)]]
assert mm(HT,H) == mm(H,HT) == I
gamma, alpha, k = Q(9,10), Q(1,10), 6
B = [[I[i][j]-gamma*H[i][j] for j in range(2)] for i in range(2)]
Bk = mp(B,k)
P = [[(1-alpha)*I[i][j]+alpha*Bk[i][j] for j in range(2)] for i in range(2)]
PTP = mm(list(map(list, zip(*P))),P)
r2 = Q(320981373747028901,312500000000000000)
assert PTP == [[r2,Q(0)],[Q(0),r2]]
def q(t): return t**5 + 6*t**4 + 15*t**3 + 2*t**2 + 285*t - 264
assert q(gamma**2) == -Q(209347032999,10000000000)
# Pure-rotation polynomial expanded with exact complex-pair arithmetic.
def cm(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
for c in [Q(n,7) for n in range(15)]:
    z = (Q(1),Q(0))
    for _ in range(6): z=cm(z,(Q(1),-c))
    mu = (1-alpha+alpha*z[0],alpha*z[1])
    assert mu[0]**2+mu[1]**2-1 == c**2*q(c**2)/100
lo,hi=Q(9,10),Q(1)
for _ in range(60):
    mid=(lo+hi)/2
    if q(mid**2)<0:lo=mid
    else:hi=mid
out['PH1_178']={'P':P,'norm_squared':r2,'norm':sqrt(float(r2)),
                 'Gamma_star':float((lo+hi)/2),'q_081':q(gamma**2)}
# Additional boundary case valid also for pure-rotation restriction.
J=[[Q(0),Q(1)],[-Q(1),Q(0)]]
C=[[I[i][j]-J[i][j] for j in range(2)] for i in range(2)]
C2=mp(C,2)
R=[[Q(3,5)*I[i][j]+Q(2,5)*C2[i][j] for j in range(2)] for i in range(2)]
assert mm(list(map(list,zip(*R))),R)==I
assert R!=I
out['PH1_178']['additional_boundary']={'P':R,'norm_squared':Q(1)}

# PH1_233: exact first-step law. theta_1 is +1 iff s_0=0,
# independent of a_0. Subsequent actor steps are zero.
initial=[]
for s in range(2):
    for a in range(2):
        reward=1 if s==a else -1
        score=1 if a==0 else -1
        theta=reward*score
        initial.append((s,a,theta,Q(1,4)))
assert all(theta==(1 if s==0 else -1) for s,a,theta,m in initial)
res233={'first_step_law':initial,'analytic_lhs':'gamma * tanh(1)',
        'analytic_rhs':'K * gamma ** (t-1)'}
for gamma in [Q(1,2),Q(9,10)]:
    # theta is equally +/-1. Symmetry gives unconditional next state
    # marginal exactly (1/2,1/2) at every time.
    assert sum(m for s,a,th,m in initial if th==1)==Q(1,2)
    res233[str(gamma)]={'lhs':float(gamma)*tanh(1),
                        'rhs_coefficients':[gamma**(t-1) for t in range(1,14)]}
out['PH1_233']=res233
text=json.dumps(out,ensure_ascii=False,indent=2,default=str)
print(text)
from pathlib import Path
Path(__file__).with_name('verification_results.json').write_text(text)
