from math import log,sqrt
from fractions import Fraction
# Primary record: H=1, K=1, d=2, |Phi|=2, |Upsilon|=1, alpha_max=1.
N=800; delta=0.05
print('Theorem3.1',{'N':N,'D':0.5,'rhs':sqrt(8*log(2/delta)/N),'best_uniform_error':0.5})
# Extension: H=2, Phi={phi_true1,phi_bad1,phi_const}; Upsilon singleton.
# Data uses a,b equally at both steps (each four sequence aa,ab,ba,bb equally often).
for n in [10**6,10**8,10**12]:
 for c in [1.,10.,100.]:
  e=sqrt(8*log(6/delta)/n)
  beta=2*c*sqrt(log(16*n/delta)/n)
  q1=1/sqrt(Fraction(1,2)+Fraction(1,n))
  q2=1/sqrt(1+Fraction(1,n))
  G1=2*(beta+e)*q1+2*e
  G2=2*(beta+e)*q2+2*e
  V2=max(1-G2,0)
  Qa=max(n/(n+2)*V2-G1,0)
  Qc=max(.25-G1,0)
  rhs=4*(2*e+(beta+e)*(q1+q2))
  print('Theorem4.1',{'n':n,'c':c,'epsilon':e,'beta':beta,'Gamma1':G1,'Gamma2':G2,'Qa':Qa,'Qc':Qc,'RHS':rhs,'gap':.25,'violated':Qa>Qc and rhs<.25})
# The paper also prints ||phi||_Lambda without a square root in an explanatory line.
# Evaluate that literal alternative too; it also violates Theorem 4.1.
n=10**6; c=1.; e=sqrt(8*log(6/delta)/n); beta=2*c*sqrt(log(16*n/delta)/n)
q1=1/(.5+1/n); q2=1/(1+1/n)
G1=2*(beta+e)*q1+2*e; G2=2*(beta+e)*q2+2*e
Qa=max(n/(n+2)*max(1-G2,0)-G1,0); Qc=max(.25-G1,0)
print('Theorem4.1 literal squared norm',{'Qa':Qa,'Qc':Qc,'RHS':4*(2*e+(beta+e)*(q1+q2)),'gap':.25})
