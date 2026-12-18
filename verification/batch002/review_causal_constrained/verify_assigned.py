from fractions import Fraction as F
from itertools import combinations, product
import json
from pathlib import Path

OUT = {}

# PH1_144: directly solve (I-gamma P)V = r_pi over exact rationals.
P = ((F(3,4),F(1,4)),(F(1,4),F(3,4)))
gamma=F(1,2)
r=((F(2),F(8)),(F(4),F(3)))
ct=((F(1),F(4)),(F(1),F(3,4)))
cb=((F(1),F(3,2)),(F(1),F(1,4)))
def solve2(M,b):
    a,c=M[0]; d,e=M[1]; det=a*e-c*d
    return ((e*b[0]-c*b[1])/det,(-d*b[0]+a*b[1])/det)
M=tuple(tuple(F(i==j)-gamma*P[i][j] for j in range(2)) for i in range(2))
def value(z,x=F(0),y=F(0)):
    zz=((1-x)*z[0][0]+x*z[0][1],(1-y)*z[1][0]+y*z[1][1])
    v=solve2(M,zz)
    return v,sum(v)/2
vr,jr=value(r); vc,jc=value(cb)
ar=tuple(tuple(r[s][a]+gamma*sum(P[s][j]*vr[j] for j in range(2))-vr[s] for a in range(2)) for s in range(2))
ac=tuple(tuple(cb[s][a]+gamma*sum(P[s][j]*vc[j] for j in range(2))-vc[s] for a in range(2)) for s in range(2))
assert vr==(F(14,3),F(22,3)) and jr==6 and jc==2
assert ar==((0,6),(0,-1)) and ac==((0,F(1,2)),(0,F(-3,4)))
assert value(cb,F(1),F(1))[1]==F(7,4)
assert value(r,F(1),F(1))[1]==11
assert value(r,F(1),F(2,3))[1]==F(34,3)
# Exact feasible polygons for true and bad costs; a linear objective attains max at vertices.
true_vertices=((F(0),F(0)),(F(0),F(1)),(F(1,12),F(1)))
bad_vertices=((F(0),F(0)),(F(0),F(1)),(F(1),F(1)),(F(1),F(2,3)))
assert max(value(r,x,y)[1] for x,y in true_vertices)==6
assert max(value(r,x,y)[1] for x,y in bad_vertices)==F(34,3)
OUT['PH1_144']={'Vr':vr,'Jr_expert':jr,'Vc_bad':vc,'Jc_bad_expert':jc,'Ar':ar,'Ac':ac,'Jr_alt':value(r,F(1),F(1))[1],'Jc_bad_alt':value(cb,F(1),F(1))[1],'true_vertices':true_vertices,'bad_optimum':F(34,3)}

# PH1_150: derive lines from original reward,cost data and the discount sum.
rw=(F(3),F(2),F(0)); costs=(F(2),F(1),F(0)); threshold=F(2)
def lag(i,l): return rw[i]/(1-gamma)+l*(threshold-costs[i]/(1-gamma))
lines=[(lag(i,0),lag(i,1)-lag(i,0)) for i in range(3)]
assert lines==[(6,-2),(4,0),(0,2)]
# For 1<=lambda<=2, line 2 is 4 and both others <=4; outside this interval g>4.
for l in (F(1),F(3,2),F(2)):
    assert max(lag(i,l) for i in range(3))==4
    assert (lag(0,l)+lag(2,l))/2==3
OUT['PH1_150']={'dual_lines':lines,'argmin_interval':[1,2],'midpoint_value':3,'optimal_value':4,'infeasible_line':[2,-3]}

# PH1_156: all 3^7 directed/bidirected mixed graphs on the skeleton.
vertices=('C1','C2','X','Z','Y'); n=5
edges=((0,1),(0,2),(1,2),(0,3),(1,3),(0,4),(1,4))
neighbors={i:set() for i in range(n)}
for i,j in edges:neighbors[i].add(j);neighbors[j].add(i)
def paths(a,b):
    result=[]
    def dfs(p):
        if p[-1]==b: result.append(tuple(p));return
        for c in neighbors[p[-1]]-set(p):dfs(p+[c])
    dfs([a]);return result
allpaths={(a,b):paths(a,b) for a,b in combinations(range(n),2)}
queries=[]
for a,b in combinations(range(n),2):
    other=set(range(n))-{a,b}
    for k in range(len(other)+1):
        for s in combinations(other,k):queries.append((a,b,frozenset(s)))
def make(c):
    marks={}; reach=[[False]*n for _ in range(n)]
    for (a,b),v in zip(edges,c):
        ma,mb=((0,1),(1,0),(1,1))[v]
        marks[a,b]=ma; marks[b,a]=mb
        if (ma,mb)==(0,1):reach[a][b]=True
        if (ma,mb)==(1,0):reach[b][a]=True
    for k in range(n):
        for i in range(n):
            for j in range(n):reach[i][j]|=reach[i][k] and reach[k][j]
    if any(reach[i][i] for i in range(n)):return None
    if any(marks[a,b] and reach[a][b] for a,b in marks):return None
    return marks,reach
def separated(graph,a,b,S):
    marks,reach=graph
    def isopen(p):
        for k in range(1,len(p)-1):
            u,v,w=p[k-1:k+2]
            collider=bool(marks[v,u] and marks[v,w])
            if collider:
                if not (v in S or any(reach[v][s] for s in S)):return False
            elif v in S:return False
        return True
    return not any(isopen(p) for p in allpaths[a,b])
reference=make((0,)*len(edges))
signature=tuple(separated(reference,*q) for q in queries)
eq=[]
for c in product(range(3),repeat=len(edges)):
    graph=make(c)
    if graph is None:continue
    sig=tuple(separated(graph,*q) for q in queries)
    if sig!=signature:continue
    # Explicit maximality: every non-adjacent pair has a separating set.
    if not all(any(v and q[0]==a and q[1]==b for q,v in zip(queries,sig)) for a,b in combinations(range(n),2) if b not in neighbors[a]):continue
    eq.append((c,graph))
assert len(eq)==51
assert sum(2 not in c for c,g in eq)==14
assert all({g[0][a,b] for c,g in eq}=={0,1} for a,b in reference[0])
joint=sum(g[1][2][4] and g[1][3][4] for c,g in eq)
assert joint==0
single=[sum(g[1][u][4] for c,g in eq) for u in (2,3)]
assert single==[9,9]
def uncovered(p):return all(p[k+1] not in neighbors[p[k-1]] for k in range(1,len(p)-1))
relevant=[]
for p in paths(2,3):
    if p[1]==0 and p[-2]==1 and uncovered(p):relevant.append(p)
assert not relevant
OUT['PH1_156']={'MAG_count':len(eq),'DAG_count':sum(2 not in c for c,g in eq),'joint_ancestors':joint,'singleton_ancestors':single,'PAG_all_circles':True,'relevant_connectors_XC1_C2Z':relevant}

result=json.dumps(OUT,default=str,indent=2)
Path(__file__).with_name('verification_results.json').write_text(result)
print(result)
