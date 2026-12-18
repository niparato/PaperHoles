"""Independent arithmetic checks of three batch-09 records (intermediate work)."""
from fractions import Fraction
import json
import math
from pathlib import Path
import numpy as np


def check_1270():
    # On [-1,1], these functions depend only on zero/nonzero; two representatives
    # compute the exact suprema. The anchor in each coordinate is zero.
    F = [[0, 0], [0, 0]]
    G = [[-1, 1], [1, 1]]
    H = [[-1, 1], [1, 3]]
    def p1(s, t):
        return max(abs(s[0]-v) for v in s) + max(abs(u-v) for u,v in zip(s,t))
    def p2(s,t):
        return max(p1(s[0],r) for r in s) + max(p1(r,q) for r,q in zip(s,t))
    v = dict(FG=p2(F,G), GH=p2(G,H), GG=p2(G,G), FH=p2(F,H))
    v['triangle_left'] = v['GG'] + v['FH']
    v['triangle_right'] = v['FG'] + v['GH']
    assert v['triangle_left'] > v['triangle_right']
    return v


def check_1286():
    N,L=100,3
    support=Fraction(2,3)
    inclusion=2*support-1
    variance=Fraction(2,9)
    rhs=math.sqrt(2*math.log(L)*float(variance))+2*math.log(L)/3
    # A realizable cumulative-size history (eta=1): two rounds (0,7).
    # On the next round, reverse the experts' sets to sizes (7,0).
    w=1/(1+math.exp(-14))
    repaired_lhs=7*(2*w-1)
    repaired_rhs=7*(math.sqrt(2*math.log(2)*w*(1-w))+2*math.log(2)/3)
    assert N*inclusion > rhs and repaired_lhs>repaired_rhs
    return dict(expected_size=str(N*inclusion),variance=str(variance),rhs=rhs,
                repaired_example=dict(weight=w,lhs=repaired_lhs,rhs=repaired_rhs))


def information_gain(variances,T,noise_var):
    counts=np.zeros(len(variances),dtype=int)
    for _ in range(T):
        gains=np.log1p(variances/(noise_var+counts*variances))/2
        counts[np.argmax(gains)]+=1
    return float(np.log1p(counts*variances/noise_var).sum()/2)


def simulate(f,c,vf,vc,T,delta,seed,clip=True):
    # Independent, diagonal GP posteriors; evaluate f and C jointly, as Algorithm 1.
    rng=np.random.default_rng(seed)
    R=len(f); rows=np.arange(R); true=np.stack((f,c),axis=1)
    v=np.array([vf,vc]); noise_var=.01
    counts=np.zeros((R,2),dtype=int)
    sums=np.zeros((R,2,2))
    lower=np.full((R,2,2),-np.inf);upper=-lower
    beta=2*math.log(8*T/delta)
    complete_coverage=np.ones(R,dtype=bool)
    for t in range(1,T+1):
        variance=1/(1/v[None,:,:]+counts[:,None,:]/noise_var)
        mean=variance*sums/noise_var
        lo=mean-np.sqrt(beta*variance);hi=mean+np.sqrt(beta*variance)
        if clip:
            lower=np.maximum(lower,lo);upper=np.minimum(upper,hi)
        else:
            lower,upper=lo,hi
        complete_coverage &= ((true>=lower)&(true<=upper)).all(axis=(1,2))
        safe=lower[:,1,:]>0
        anysafe=safe.any(axis=1)
        threshold=np.where(safe,lower[:,0,:],-np.inf).max(axis=1)
        roi=(upper[:,1,:]>=0)&(upper[:,0,:]>=threshold[:,None])
        uncertain=(upper[:,1,:]>=0)&(lower[:,1,:]<=0)
        af=np.where(anysafe[:,None],upper[:,0,:]-threshold[:,None],upper[:,0,:]-lower[:,0,:])
        ac=upper[:,1,:]-lower[:,1,:]
        af=np.where(roi,af,-np.inf)
        ac=np.where(roi&uncertain,ac,-np.inf)
        xf=af.argmax(axis=1);xc=ac.argmax(axis=1)
        choice=np.where(af[rows,xf]>=ac[rows,xc],xf,xc)
        if t==T:
            ci_lower=np.where(roi,lower[:,0,:],-np.inf).max(axis=1)
            ci_upper=np.where(roi,upper[:,0,:],-np.inf).max(axis=1)
            alpha=np.maximum(af.max(axis=1),ac.max(axis=1))
        observations=true[rows,:,choice]+.1*rng.standard_normal((R,2))
        counts[rows,choice]+=1
        sums[rows,:,choice]+=observations
    fstar=np.where(c>0,f,-np.inf).max(axis=1)
    included=(ci_lower<=fstar)&(fstar<=ci_upper)
    return dict(runs=R,included=int(included.sum()),coverage=float(included.mean()),
                all_pointwise_CIs_valid=int(complete_coverage.sum()),
                mean_CI=[float(ci_lower.mean()),float(ci_upper.mean())],
                minimum_lower=float(ci_lower.min()),mean_alpha=float(alpha.mean()),
                counts_min=counts.min(axis=0).tolist(),counts_max=counts.max(axis=0).tolist())


def check_1274():
    T=1000;delta=.05;vf=vc=np.ones(2)
    beta=2*math.log(8*T/delta);C1=8/math.log(101)
    gamma=information_gain(vf,T,.01)+information_gain(vc,T,.01)
    fixed=simulate(np.tile([0.,2.5],(200,1)),np.tile([2.,-.001],(200,1)),vf,vc,T,delta,913)
    rng=np.random.default_rng(918)
    f=rng.standard_normal((5000,2))*[.1,1]
    c=rng.standard_normal((5000,2))*[1,.001]
    fi=np.where(c>0,f,-np.inf)
    index=fi.argmax(axis=1)
    keep=(fi.max(axis=1)>-np.inf)&(c[np.arange(len(c)),index]>.5)
    f,c=f[keep][:400],c[keep][:400]
    bayes=simulate(f,c,np.array([.01,1]),np.array([1,1e-6]),4000,.01,919)
    beta_b=2*math.log(8*4000/.01)
    gamma_b=information_gain(np.array([.01,1]),4000,.01)+information_gain(np.array([1,1e-6]),4000,.01)
    return dict(fixed_constants=dict(beta=beta,C1=C1,gamma=gamma,epsilon_min=math.sqrt(beta*C1*gamma/T)),
                fixed=fixed,conditional_bayes=bayes,
                bayes_constants=dict(beta=beta_b,gamma=gamma_b,epsilon_min=math.sqrt(beta_b*C1*gamma_b/4000)),
                caveat='Finite-horizon failures do not refute a literal existential epsilon_f statement. Conditioning on Assumption 2 is separately material. Classified proof gap.')


if __name__=='__main__':
    data={'PH2_1270':check_1270(),'PH2_1286':check_1286(),'PH2_1274':check_1274()}
    print(json.dumps(data,indent=2))
    Path(__file__).with_suffix('.json').write_text(json.dumps(data,indent=2))
