from math import log,sqrt,exp
from random import Random

def run(T):
 rng=Random(969); k=7; d=6; delta=.05
 beta=log(T*T*(1+6*T)/delta)
 eta=sqrt(d*log(T)*log(k)/T)
 n=[0]*k; f=[1.]*k; pi=[1/k]*k; updates=0; reg=0.; stable=None; first=None
 for t in range(1,T+1):
  reg+=1-pi[0]
  u=rng.random(); a=0
  while a<k-1 and u>pi[a]:u-=pi[a];a+=1
  n[a]+=1
  oldf=f
  loss=sum(n[j]*f[j]*f[j] for j in range(1,k))
  switch=loss>=5*beta
  if switch:
   updates+=1
   if first is None:first=t
   f=[1.]+[min(1.,sqrt(beta/nj)) if nj else 1. for nj in n[1:]]
   pi=[1/k]*k
   if min(n[1:])>beta and stable is None: stable=t
  p=[pi[j]*exp(eta*oldf[j]) for j in range(k)]
  denom=sum(p);pi=[x/denom for x in p]
 print({'T':T,'beta':beta,'eta':eta,'updates':updates,'first_switch':first,'stable_all_switches_after':stable,'regret':reg,'regret_per_T':reg/T,'min_counts':min(n),'last_total_loss':sum(n[j]*f[j]*f[j] for j in range(1,k)),'6beta':6*beta,'pi_opt':pi[0]})
for T in [100000,1000000]: run(T)
