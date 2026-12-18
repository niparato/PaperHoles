"""Independent exact check for PH1_001.

The user record omitted its transition table. The table below is an explicit
completion, chosen independently, reproducing all displayed Q and policy values.
It is not a claim to have recovered the omitted original file.
"""
from itertools import product
import json
from pathlib import Path
import sympy as s
import numpy as np

F = s.Rational
n, m = 3, 2
g = F(1, 2)
R = s.Matrix([4, 0, 0, 4, 0, 1])
P = s.Matrix([
    [F(3,4),F(1,8),F(1,8)],
    [F(3,4),F(1,8),F(1,8)],
    [F(1,8),F(3,4),F(1,8)],
    [F(1,8),F(3,4),F(1,8)],
    [F(3,8),F(3,8),F(1,4)],
    [F(1,8),F(1,8),F(3,4)],
])
rho = s.ones(n*m,1)/6
eta = F(1,10000)

def policy_value(pi):
    p = s.Matrix([list(P[x*m+pi[x],:]) for x in range(n)])
    r = s.Matrix([R[x*m+pi[x]] for x in range(n)])
    v = (s.eye(n)-g*p).inv()*r
    q = R+g*P*v
    return v,q,(sum(v)/n)

policies = [(pi,*policy_value(pi)) for pi in product(range(m),repeat=n)]
opt = max(policies,key=lambda x:x[3])
pi,vs,qs,js = opt
assert qs == R+g*P*s.Matrix([max(qs[x*m:x*m+m]) for x in range(n)])

solutions=[]
for nextactions in product(range(m),repeat=n*m):
    trans=s.zeros(n*m)
    for row in range(n*m):
        for state in range(n):
            trans[row,state*m+nextactions[row]]=P[row,state]
    q=(s.eye(n*m)-g*trans).inv()*R
    op=s.Matrix([R[row]+g*max(sum(P[row,x]*q[x*m+a] for x in range(n)) for a in range(m)) for row in range(n*m)])
    if q==op and q not in solutions:
        solutions.append(q)
assert len(solutions)==1
qh=solutions[0]
greedy=tuple(max(range(m),key=lambda a:qh[x*m+a]) for x in range(n))
vg,qg,jg=policy_value(greedy)
gap=max(abs(x-y) for x,y in zip(qs,qh))
eps=eta*n*m*m/min(rho)
valueh=(rho.T*qh)[0]

# Positive-slack representation: slack = A Q - r, all twelve inequalities.
A=s.zeros(n*m*m,n*m); rr=s.zeros(n*m*m,1)
for state,a,ap in product(range(n),range(m),range(m)):
    row=(state*m+a)*m+ap
    A[row,state*m+a]=1
    for sp in range(n): A[row,sp*m+ap]-=g*P[state*m+a,sp]
    rr[row]=R[state*m+a]
assert min(A*qh-rr)>=0
AA=np.array(A,dtype=float); Rr=np.array(rr,dtype=float).ravel()
rh=np.array(rho,dtype=float).ravel()
q=np.array(qh,dtype=float).ravel()+.1
ef=float(eta)
def objective(x):
    z=AA@x-Rr
    return rh@x-ef*np.log(z).sum() if min(z)>0 else np.inf
for iteration in range(100):
    z=AA@q-Rr
    grad=rh-ef*AA.T@(1/z)
    hess=ef*(AA.T/(z*z))@AA
    d=np.linalg.solve(hess,-grad)
    if max(abs(grad))<1e-10: break
    step=1.
    while objective(q+step*d)>objective(q)+.01*step*(grad@d):
        step*=.5
        if step<1e-14: break
    q+=step*d
lam=ef/(AA@q-Rr)
lamsa=lam.reshape(n,m,m).sum(axis=2)
pid=lamsa/lamsa.sum(axis=1,keepdims=True)
pdd=np.array([sum(pid[x,a]*np.array(P[x*m+a,:],dtype=float).ravel() for a in range(m)) for x in range(n)])
rdd=(np.array(R,dtype=float).reshape(n,m)*pid).sum(axis=1)
jd=float(np.linalg.solve(np.eye(n)-.5*pdd,rdd).mean())

out={
 'transition_table_qualification':__doc__,
 'P':[[str(v) for v in P.row(i)] for i in range(n*m)],
 'R':[str(v) for v in R],
 'gamma':str(g),'rho':[str(v) for v in rho],'eta':str(eta),
 'optimal_policy_1_based':[a+1 for a in pi],
 'optimal_J':str(js),'optimal_Q':[str(v) for v in qs],
 'LP_Q':[str(v) for v in qh],'LP_objective':str(valueh),
 'sup_Q_gap':str(gap),'barrier_to_LP_bound':str(eps),
 'Theorem1_error_lower':str(gap-eps),'Theorem1_claim_upper':str(eps),
 'LP_greedy_policy_1_based':[a+1 for a in greedy],'LP_greedy_J':str(jg),
 'minimum_greedy_gap':str(min(abs(qh[2*x]-qh[2*x+1]) for x in range(n))),
 'Theorem2_2_actual_gap':str(js-jg),'Theorem2_2_claim_upper':str(eps*(1+g)/(1-g)),
 'Theorem2_1_gap_lower':str(js-valueh),'Theorem2_3_gap_lower':str(jg-valueh),
 'Theorem2_1_3_claim_upper':str(eta*n*m*m),
 'numerical':{'barrier_Q':q.tolist(),'dual_policy':pid.tolist(),'dual_J':jd,
   'primal_error':float(max(abs(q-np.array(qs,dtype=float).ravel()))),
   'distance_to_LP':float(max(abs(q-np.array(qh,dtype=float).ravel()))),
   'dual_constraint_residual':float(max(abs(AA.T@lam-rh))),
   'dual_objective':float(lam@Rr)},
 'two_state_closed_form':{
   'P':'Every transition row is (1/2,1/2)', 'R':'(4,0;0,4)',
   'rho':'Uniform 1/4','Qstar':'(8,4;4,8)','Qhat':'(6,2;2,6)',
   'Qtilde':'Qhat + 8 eta times the all-ones vector',
   'Theorem1_actual_error_eta_1e4':'2499/1250',
   'Theorem1_claim_upper_eta_1e4':'2/625',
   'dual_policy':'Uniform','Jstar':'8','Jdual':'4'
 }
}
assert qs==s.Matrix([F(112,15),F(52,15),F(52,15),F(112,15),F(16,5),F(47,15)])
assert qh==s.Matrix([F(2205,319),F(929,319),F(941,319),F(2217,319),F(63,29),F(75,29)])
assert gap-eps>eps and js-jg>eps*(1+g)/(1-g)
assert min(P)>=F(1,8) and all(sum(P.row(i))==1 for i in range(n*m))
path=Path(__file__).with_name('PH1_001_results.json')
path.write_text(json.dumps(out,indent=2,ensure_ascii=False))
print(json.dumps(out,indent=2,ensure_ascii=False))
