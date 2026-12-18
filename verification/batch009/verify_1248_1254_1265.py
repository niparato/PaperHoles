from fractions import Fraction as F
import json, math

out={}
# 1248: all numerical parts of the countable dyadic-half-set example.
tau=F(15,32); qlo=F(1,16); qhi=F(15,16); qs=F(1,8)
zmin=-tau; zmax=F(16,15)*qhi-tau
unsafe=(qlo+qhi)/2-tau; safe=qs-tau
assert unsafe==F(1,32) and safe==F(-11,32)
assert zmax-zmin==1 and safe<=-F(1,4) and F(1,4)>F(1,16)
# log 4 < 2, so for n_f >= 2048 inflation < sqrt(2)/32 < 1/16.
upper_u=F(16,15)*qlo-tau+F(1,16)
assert upper_u < -F(1,64)
assert qhi+zmin > qlo and qs>qlo and tau>qlo
out['PH2_1248']={'g_unsafe':str(unsafe),'g_safe':str(safe),
 'estimate_interval':[str(zmin),str(zmax)],
 'inflation_n5120':2*math.sqrt(math.log(4)/(2*2048)),
 'Uplus_rational_strict_upper':str(upper_u),
 'unsafe_min_cost':str(qlo),'safe_cost_at_least':str(qs),
 'success_probability_n_ge_5120':0}

# 1254: reproduce the record's shifted example and a strengthened XOR example.
tv=lambda p,q:sum(abs(a-b) for a,b in zip(p,q))/2
p=[F(1,4)]*4;q=[F(1,5),F(3,10),F(1,5),F(3,10)]
assert tv(p,q)==F(1,10)
out['PH2_1254_record']={'TV_Gc':str(tv(p,q)),'TV_A':'0',
 'Y1_given_A1':['1/2','3/5'], 'Y1_given_B1':['1/2','1/2'],
 'note':'The record verifies the proper-subset clause only for A, not for B.'}
p=[F(2,5),F(1,10),F(1,5),F(3,10)]
q=[F(7,20),F(3,20),F(1,4),F(1,4)]
assert sum(p)==sum(q)==1 and all(x>0 for x in p+q)
assert tv(p,q)==F(1,10)
assert p[0]+p[1]==q[0]+q[1]==F(1,2)
assert p[1]+p[3]==q[1]+q[3]==F(2,5)
def xor_conditionals(z):
 return [z[1]/(z[0]+z[1]),z[2]/(z[2]+z[3]),z[2]/(z[0]+z[2]),z[1]/(z[1]+z[3])]
cp,cq=xor_conditionals(p),xor_conditionals(q)
assert all(a!=b for a,b in zip(cp,cq))
out['PH2_1254_strengthened']={'P_e':list(map(str,p)),'P_eprime':list(map(str,q)),
 'TV_Gc':str(tv(p,q)),'TV_A':'0','TV_B':'0',
 'Y1_given_A0_A1_B0_B1_e':list(map(str,cp)),
 'Y1_given_A0_A1_B0_B1_eprime':list(map(str,cq)),
 'TV_independent_spurious_Bernoulli_01_to_09':'4/5'}

# 1265: independently build weighted h-space; centered u-blocks are represented
# through their exact Gram matrices. No imported certificate is executed.
N=16;S=512;b=F(3,5);a=F(18,25);k=2**N-1
w=[F(28,5*S*S)]+[F(7*2**(i-1),5*S*S) for i in range(1,N+2)]
remaining=1-sum(w)-F(k,S*S)
assert remaining==F(13104,S*S)>0
dot=lambda x,y:sum(wi*xi*yi for wi,xi,yi in zip(w,x,y))
v=[]
for i in range(N+1):
 v.append([b**i*(1 if t in (0,i+1) else 2 if 1<=t<=i else 0) for t in range(N+2)])
def sub(x,y):return [xi-yi for xi,yi in zip(x,y)]
def scale(x,c):return [xi*c for xi in x]
c={j:F(7,5*S)*b**(j-1) for j in range(1,N+2)}
AA={};ms={}
for j in range(1,N+1):
 m=2**(j-1); ms[j]=m
 d=sub(v[j-1],v[j]);AA[j]=scale(d,1/(m*c[j]))
 assert dot(v[j],d)==0
 assert dot(d,d)==m*c[j]**2
 assert dot(AA[j],AA[j])==F(1,m)
 # Adding centered u vectors gives diag 1 and offdiag 0 exactly.
 assert dot(AA[j],AA[j])+1-F(1,m)==1
 assert dot(AA[j],AA[j])-F(1,m)==0
 assert dot(v[j-1],AA[j])==c[j] and dot(v[j],AA[j])==0
tau=F(6,S);g0=scale(v[0],1/tau);z=scale(v[N],c[N]/dot(v[N],v[N]))
assert dot(g0,g0)==F(7,36)
assert dot(z,z)==F(7,18*2**(N-1))
endpoint_checks=0
for j in range(1,N+1):
 for r in [v[j-1],v[j]]:
  for atom in list(AA.values())+[g0,z]:
   assert abs(dot(r,atom))<=c[j]
   endpoint_checks+=1
 # All other atoms have zero u-components in group j; their correlations
 # throughout the group interpolate linearly between these endpoints.
for i in range(N+1):
 assert dot(v[i],v[i])==F(7,S*S)*a**i
assert max(abs(dot(v[1],atom)) for atom in list(AA.values())+[g0,z])==c[2]
assert dot(v[1],v[0])==tau*c[2] # atomic-norm dual certificate, tau*=tau
E=dot(v[N],v[N]);rhs=8*tau*tau/k
assert E>rhs
assert dot(v[N],AA[N])==0
assert dot(v[N],z)==c[N]
D=E+c[N]**2; rhs11=32*tau*tau/k
assert D/2>rhs11
out['PH2_1265']={'N':N,'k':k,'S':S,'tau_star':str(tau),
 'endpoint_correlation_checks':endpoint_checks,'g0_norm_squared':str(dot(g0,g0)),
 'z_norm_squared':str(dot(z,z)),'E_exact':str(E),'rhs_exact':str(rhs),
 'E_float':float(E),'rhs_float':float(rhs),'ratio':float(E/rhs),
 'D_float':float(D),'Theorem11_rhs':float(rhs11),'expected_D_ratio':float(D/(2*rhs11)),
 'ratio_N12':float(F(7,288)*a**12*(2**12-1)),
 'ratio_N13':float(F(7,288)*a**13*(2**13-1)),
 'ratio_N20':float(F(7,288)*a**20*(2**20-1))}
print(json.dumps(out,indent=2,ensure_ascii=False))
