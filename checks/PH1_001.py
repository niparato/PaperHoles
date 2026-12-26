from fractions import Fraction as F
from itertools import product
import sympy as sp

P = [[(F(3,4),F(1,8),F(1,8))]*2, [(F(1,8),F(3,4),F(1,8))]*2, [(F(3,8),F(3,8),F(1,4)),(F(1,8),F(1,8),F(3,4))]]
R = [[4,0],[0,4],[0,1]]
g = F(1,2); rho = F(1,6); eta = F(1,10000); w = 1
assert all(sum(p)==1 and min(p)>0 for row in P for p in row)
assert sum([rho]*6)==1 and 0<g<1 and eta>0 and w>0
assert max(abs(r) for row in R for r in row)==4
# The true Bellman fixed point, using its greedy policy.
policy=(0,1,0)
M=sp.Matrix([[int(i==j)-sp.Rational(g)*sp.Rational(P[i][policy[i]][j]) for j in range(3)] for i in range(3)])
v=M.inv()*sp.Matrix([R[i][policy[i]] for i in range(3)])
q=[[F(R[s][a]+g*sum(P[s][a][j]*v[j] for j in range(3))) for a in range(2)] for s in range(3)]
assert all(q[s][policy[s]]==max(q[s]) for s in range(3))
# Solve the fixed point of the LP operator for a maximizing next action at each pair.
Fq=lambda z,s,a,ap: F(R[s][a])+g*sum(P[s][a][j]*z[j][ap] for j in range(3))
for choices in product(range(2),repeat=6):
 A=sp.eye(6); b=sp.zeros(6,1)
 for s,a in product(range(3),range(2)):
  i=2*s+a; b[i]=R[s][a]
  for j in range(3): A[i,2*j+choices[i]]-=sp.Rational(g*P[s][a][j])
 x=A.inv()*b
 h=[[F(x[2*s+a]) for a in range(2)] for s in range(3)]
 if all(h[s][a]==max(Fq(h,s,a,ap) for ap in range(2)) for s,a in product(range(3),range(2))): break
else: raise AssertionError('no fixed point')
tq=lambda z,s,a: F(R[s][a])+g*sum(P[s][a][j]*max(z[j]) for j in range(3))
assert all(q[s][a]==tq(q,s,a) for s,a in product(range(3),range(2)))
d=max(abs(q[s][a]-h[s][a]) for s,a in product(range(3),range(2)))
bound=eta*len(list(product(range(3),range(2),range(2))))/rho
assert d-bound>bound
# An explicit witness to the failed implication in Lemma 3.
s,a=2,0
assert max(Fq(h,s,a,ap) for ap in range(2))==h[s][a]<tq(h,s,a)
print('Q*',q,'Qhat',h)
print('distance',d,'bound',bound,'lower',d-bound)
print('Fmax',max(Fq(h,s,a,ap) for ap in range(2)),'T',tq(h,s,a),'gap',tq(h,s,a)-h[s][a])
print('eta',eta,'rho',rho,'P',P)
print('OK')
