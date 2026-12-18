"""Independent exact checks for PH1_014 / PH1_023 / PH1_067.
Paper sources are primary PDFs; outputs do not assume the supplied verdicts.
"""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
import json
from pathlib import Path

def solve(A,b):
 n=len(b); M=[[F(x) for x in row]+[F(v)] for row,v in zip(A,b)]
 for j in range(n):
  p=next(i for i in range(j,n) if M[i][j]);M[j],M[p]=M[p],M[j]
  d=M[j][j]; M[j]=[x/d for x in M[j]]
  for i in range(n):
   if i!=j:
    d=M[i][j];M[i]=[x-d*y for x,y in zip(M[i],M[j])]
 return [row[-1] for row in M]

def ors(gamma,prob_stay):
 f=[(0,0),(0,1),(0,0),(2,2),(1,3)]
 layer=[0,1,1,2,2]; phi=list(map(F,layer));n=len(f)
 pd=[(F(1,2),F(1,2)),(1-prob_stay,prob_stay)]+[(F(1,2),F(1,2))]*3
 if prob_stay==1:pd[4]=(F(1),F(0))
 P=[[sum(pd[s][a] for a in range(2) if f[s][a]==t) for t in range(n)] for s in range(n)]
 M=solve([[F(s==t)-gamma*P[s][t] for t in range(n)] for s in range(n)],[(1-gamma)*sum(P[s][t]*phi[t] for t in range(n)) for s in range(n)])
 ma=[[(1-gamma)*phi[t]+gamma*M[t] for t in row] for row in f]
 vals=[]
 for pi in product(range(2),repeat=n):
  vals.append(solve([[F(s==t)-gamma*F(f[s][pi[s]]==t) for t in range(n)] for s in range(n)],[-ma[s][pi[s]] for s in range(n)]))
 V=[max(v[s] for v in vals) for s in range(n)]
 Q=[[-ma[s][a]+gamma*V[f[s][a]] for a in range(2)] for s in range(n)]
 assert all(V[s]==max(Q[s]) for s in range(n))
 a4=all(layer[f[s][a]]<=layer[f[t][b]] for s,t,a,b in product(range(n),range(n),range(2),range(2)) if layer[t]==layer[s]+1)
 assert a4
 assert Q[4][1]>Q[4][0]
 return {'gamma':str(gamma),'prob_stay_at_1':str(prob_stay),'M':list(map(str,M)),'M4_actions':list(map(str,ma[4])),'V':list(map(str,V)),'Q4':list(map(str,Q[4])),'A4_all_successors':a4}

# Formula tuple syntax uses the original SpectRL disjoint split i, i+1.
def reach(target,safe):return ('reach',frozenset(target),frozenset(safe))
def seq(*args):
 r=args[0]
 for a in args[1:]:r=('seq',r,a)
 return r
def either(*args):
 r=args[0]
 for a in args[1:]:r=('or',r,a)
 return r

def eval_phi(phi,z):
 @lru_cache(None)
 def ev(p,z):
  if p[0]=='reach':return any(x in p[1] for x in z) and all(x in p[2] for x in z)
  if p[0]=='or':return ev(p[1],z) or ev(p[2],z)
  return any(ev(p[1],z[:i]) and ev(p[2],z[i:]) for i in range(1,len(z)))
 return ev(phi,tuple(z))

V={'s':0,'u':1,'p':2,'w':3,'m':4,'t':5}
E={('s','u'):{0,1},('u','m'):{1,2,3,4},('s','p'):{0,2},('p','m'):{2,4},('p','w'):{2,3,6},('w','m'):{3,4},('m','t'):{4,5}}
phi=seq(either(seq(reach({1},{0,1}),reach({4},{1,2,3,4})),seq(reach({2},{0,2}),either(reach({4},{2,4}),seq(reach({3},{2,3,6}),reach({4},{3,4}))))),reach({5},{4,5}))

def graph_sat(E,z):
 @lru_cache(None)
 def go(u,i):
  if u=='t':return True
  return any(go(v,j) for (a,v),safe in E.items() if a==u for j in range(i+1,len(z)) if z[j]==V[v] and all(x in safe for x in z[i:j+1]))
 return z[0]==0 and go('s',0)

def orrefine(E):
 out={k:set(v) for k,v in E.items()};safety=E['u','m']
 for p,m in E:
  if m=='m' and p!='u':
   out['u',p]=set(safety);out[p,m]&=safety
 return out
ER=orrefine(E)
z=(0,1,2,6,3,4,5)
assert not graph_sat(E,z) and graph_sat(ER,z)
assert not eval_phi(phi,z)
# The supplied "equivalent on all trajectories" premise fails for original SpectRL semantics.
z_bad=(0,1,0,4,5)
assert eval_phi(phi,z_bad) and not graph_sat(E,z_bad)
# Repair only the physical MDP: acyclic, no jump back, terminal self-loop at 5.
# All complete physical paths can be enumerated; every infinite path ends in 5.
physical={0:[1,2],1:[2,4],2:[3,4,6],3:[4],4:[5],5:[],6:[3]}
paths=[]
def collect(z):
 if z[-1]==5:paths.append(tuple(z));return
 for t in physical[z[-1]]:collect(z+[t])
collect([0])
assert all(eval_phi(phi,p)==graph_sat(E,p) for p in paths)
# The whole refined graph is also represented by a disjunction of its path formulas.
def abstract_paths(E,u='s',path=()):
 if u=='t':yield path;return
 for a,b in E:
  if a==u:yield from abstract_paths(E,b,path+((a,b),))
phi_r=either(*(seq(*(reach({V[b]},ER[a,b]) for a,b in path)) for path in abstract_paths(ER)))
assert all(eval_phi(phi_r,p)==graph_sat(ER,p) for p in paths)
assert eval_phi(phi_r,z)
# Check all finite prefixes as well. Repetition at terminal does not change acceptance.
prefixes=set(p[:k] for p in paths for k in range(1,len(p)+1))
assert all(eval_phi(phi,p)==graph_sat(E,p) for p in prefixes)
assert all(eval_phi(phi_r,p)==graph_sat(ER,p) for p in prefixes)

output={
 'PH1_014_deterministic':ors(F(9,10),F(1)),
 'PH1_014_full_support':ors(F(9,10),F(9,10)),
 'PH1_023':{'proportional_objective':str(F(1)+2*F(2)), 'positive_competitor_objective':str(F(1,2)+2*F(5,2)), 'KKT_7b_proportional':['1/2','1'], 'global_supremum':6},
 'PH1_067':{'witness':z,'G':graph_sat(E,z),'Gr':graph_sat(ER,z),'phi_original_semantics':eval_phi(phi,z),'equivalence_premise_counterexample':z_bad,'on_that_path_phi':eval_phi(phi,z_bad),'on_that_path_G':graph_sat(E,z_bad),'restricted_MDP_complete_paths':paths,'restricted_MDP_prefix_count':len(prefixes),'restricted_MDP_equivalence_phi_G':True,'restricted_MDP_equivalence_phi_r_Gr':True,'phi_r_witness':eval_phi(phi_r,z)}
}
print(json.dumps(output,ensure_ascii=False,indent=2))
Path(__file__).with_name('agent_a_results.json').write_text(json.dumps(output,ensure_ascii=False,indent=2)+'\n')
