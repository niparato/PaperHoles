#!/usr/bin/env python3
"""PH4_0016. Independent audit of the two-block linear GAT recurrence.

Python >= 3.10, standard library. Run with
    python verify_ph4_0016.py --out results
    python verify_ph4_0016.py --out results --plot  # also matplotlib + numpy
Exact checks use fractions, integer square roots and directed integer intervals.
All Decimal and plotting computations are diagnostics only. No network or repo needed.
"""
import argparse
import csv
import math
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from pathlib import Path

R0, Z0 = Q(4, 5), Q(75, 64)
BITS = 160
BASE = 1 << BITS
CHECKS = (0, 1, 2, 10, 100, 1000, 7496, 7497, 10000, 29696, 29697, 100000, 1000000)


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def floorq(v):
    return v.numerator // v.denominator


def ceiling(v):
    return -floorq(-v)


def rounded(v, digits, up=False):
    k = 10 ** digits
    a = (ceiling if up else floorq)(v * k)
    i, j = divmod(abs(a), k)
    return ('-' if a < 0 else '') + f'{i}.{j:0{digits}d}'


def interval(l, h, digits=16):
    return rounded(l, digits), rounded(h, digits, up=True)


def as_decimal(v):
    return D(v.numerator) / v.denominator


# Q(sqrt(3)), represented as pairs (a,b) = a + b sqrt(3).
def quad(a, b=0):
    return Q(a), Q(b)


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def mul(x, y):
    return x[0]*y[0] + 3*x[1]*y[1], x[0]*y[1] + x[1]*y[0]


def dot(x, y):
    a = quad(0)
    for t, u in zip(x, y, strict=True):
        a = add(a, mul(t, u))
    return a


def mat(a, b):
    return [[dot(x, y) for y in zip(*b)] for x in a]


def entry(a, b, op):
    return [[op(x, y) for x, y in zip(u, v, strict=True)] for u, v in zip(a, b, strict=True)]


def block(x, y):
    return [[x if i//2 == j//2 else y for j in range(4)] for i in range(4)]


def matrix_test():
    x = [[1, 2, 2, 0, 0]]*2 + [[1, 0, 0, 2, 2]]*2
    gram = [[quad(Q(sum(a*b for a,b in zip(v,w)),5)) for w in x] for v in x]
    require(gram == block(quad(Q(9,5)), quad(Q(1,5))), 'input Gram')
    cases = [('A', quad(Q(7,16)), quad(Q(1,16)), Q(43,32), Q(103,20), Q(17,20)),
             ('B', quad(Q(1,4),Q(1,12)), quad(Q(1,4),-Q(1,12)), Q(1), Q(334,75), Q(94,75))]
    for tag, p, q, f, first_x, first_y in cases:
        adj, k, r = block(p, q), gram, R0
        psq = add(mul(p,p), mul(q,q))
        total = mul(add(p,q), add(p,q))
        require(mul(total,quad(f)) == mul(quad(2),add(psq,mul(quad(-1),mul(p,q)))), tag+' F')
        require(mul(total,quad((f+1)/3)) == psq, tag+' c')
        for layer in range(1, 9):
            # Equation (53), evaluated on all 16 entries without the scalar recurrence.
            k = entry(entry(k, mat(mat(adj,k),adj), mul), mat(mat(adj,entry(k,k,mul)),adj), add)
            a,b = k[0][0],k[0][2]
            require(k == block(a,b) and a[1] == b[1] == 0, 'block closure')
            if layer == 1:
                require((a,b) == (quad(first_x),quad(first_y)), tag+' first layer')
                require(a[0]+b[0]-4 == 4*psq[0]*Q(8,5)**2, tag+' missing term')
            r = f*r/(1+(f+1)*r*r/3)
            require((a[0]-b[0])/(a[0]+b[0]) == r, tag+' layer '+str(layer))
        print(f'{tag}: 4x4 matrix in Q(sqrt(3)), layers 1..8 exact, x1={first_x}, y1={first_y}')


def reduced_log(x, terms=52):
    """Enclose log x for 1 <= x <= 2 by a positive atanh series."""
    require(1 <= x <= 2, 'log range')
    t = (x-1)/(x+1)
    t2 = t*t
    a, p = Q(0), t
    for i in range(terms):
        a += 2*p/(2*i+1)
        p *= t2
    return a, a+2*p/((2*terms+1)*(1-t2))


LOG2 = reduced_log(Q(2))


def log_interval(x):
    require(x >= 1, 'log argument >= 1 required')
    k = x.numerator.bit_length()-x.denominator.bit_length()
    if x < 1 << k:
        k -= 1
    l,h = reduced_log(x/(1 << k))
    return l+k*LOG2[0],h+k*LOG2[1]


def sqrt_down(v):
    return Q(math.isqrt(floorq(v*(BASE**2))), BASE)


def critical_row(n, a, b):
    lo,hi = Q(a,BASE),Q(b,BASE)
    rlo, rhi = sqrt_down(Q(3,4)/hi), sqrt_down(Q(3,4)/lo)+Q(1,BASE)
    glo, ghi = (1-rhi)/(1+rhi), (1-rlo)/(1+rlo)
    v = Z0 + n
    logL = log_interval(v/Z0)
    logU = log_interval((v-1)/Z0) if n else (Q(0),Q(0))
    L, L_hi = (v+t/4 for t in logL)
    U_lo, U = (v+(1/(4*Z0) if n else 0)+t/4 for t in logU)
    if n==1:  # U_1 = z_1 exactly, and z_1 is not dyadic
        require(L_hi <= lo <= U_lo == U == Z0+1+1/(4*Z0) <= hi, 'critical n=1')
    else:
        require(L_hi <= lo <= hi <= U_lo, f'critical bounds at {n}')
    # P(z)-n <= C <= P(z)-n + 3/64 (z^-3 + z^-2/2). No floating point.
    cl = lo-log_interval(hi)[1]/4+1/(16*hi)-n
    ch = hi-log_interval(lo)[0]/4+1/(16*lo)-n+Q(3,64)*(1/lo**3+1/(2*lo**2))
    row = [n,*interval(lo,hi),*interval(rlo,rhi),*interval(glo,ghi),
           *interval(L,U),*interval(cl,ch)]
    return row,cl,ch


def check_normalized(rows):
    """Recheck critical gamma directly using (55)-(56), x=1 and y=gamma.

    At p^2+q^2=1/6 and pq=1/24, gamma maps to
    (1+gamma+4 gamma^2)/(4+gamma+gamma^2). Its derivative has numerator
    3+30 gamma+3 gamma^2, positive here. The two intervals must overlap.
    """
    lo,hi=BASE//9,(BASE+8)//9
    at={row[0]: row for row in rows}
    for n in range(max(at)+1):
        if n in at:
            q=at[n]
            require(Q(q[5]) <= Q(hi,BASE) and Q(lo,BASE) <= Q(q[6]),'normalized block ratio')
        if n==29696:
            require(100*hi<=99*BASE,'gamma below threshold')
        if n==29697:
            require(100*lo>99*BASE,'gamma above threshold')
        ql,qu=BASE*lo,BASE*hi
        dl,du=4*BASE**2+ql+lo*lo,4*BASE**2+qu+hi*hi
        lo=BASE*(BASE**2+ql+4*lo*lo)//dl
        hi=(BASE*(BASE**2+qu+4*hi*hi)+du-1)//du
    print('Independent normalized kernel update: gamma checked at',len(at),'layers')


def critical_cert(out):
    a = b = floorq(Z0*BASE)
    require(a == Z0*BASE, 'z0 dyadic')
    k = BASE**2//4
    targets = [Q(7500),Q(3*199**2,4)]
    hits = []
    rows = []
    cl,ch = Q(0),Q(10)
    for n in range(max(CHECKS)+1):
        if n in CHECKS:
            row,low,high = critical_row(n,a,b)
            rows.append(row)
            cl,ch = max(cl,low),min(ch,high)
            require(cl < ch, 'constant intervals')
        if len(hits) < len(targets):
            target = targets[len(hits)]
            if a > target*BASE:
                require(n > 0 and prev_b <= target*BASE, 'threshold certification')
                hits.append(n)
        prev_b = b
        # z -> z+1+1/(4z) is increasing above 1/2. Outward integer rounding.
        a,b = a+BASE+k//a, b+BASE+(k+b-1)//b
    require(hits == [7497,29697], 'first threshold crossings')
    require(ch-cl < Q(24,10**15), 'C bound width')
    check_normalized(rows)
    write_rows(out/'critical.csv',
               'n z_lo z_hi r_lo r_hi gamma_lo gamma_hi L_down U_up C_lo C_hi',rows)
    print('r < 1/100, 1-gamma < 1/100: first layers', *hits)
    print('C enclosed:', *interval(cl,ch,15))
    print('4C/3 enclosed:', *interval(4*cl/3,4*ch/3,15))
    print('r(100) enclosed:', *rows[4][3:5])
    return cl,ch


def finite_checks():
    """Exact general finite bounds, difference identity, fixed point factorization."""
    count = 0
    for f in map(Q,['1/2','3/4','99/100','1','101/100','43/32','3/2','7/4','2']):
        s,a = f*f,(f+1)/2
        for start in (Q(1,10),R0,Q(1),Q(5)):
            z = z0 = Q(3,4)/(start**2)
            hsum,power,cost = Q(0),Q(1),Q(0)
            for n in range(1,9):
                zp = (z+a+a*a/(4*z))/s
                if f>1:
                    star = a*a/(s-1)
                    require(s*(zp-star) == (z-star)*(1-(s-1)/(4*z)), 'factor')
                    lower = min(z0,star)
                else:
                    lower = z0
                if n>1:
                    hj = power/hsum
                    cost += hj/4
                    require(power*(a*a/z-(s-1)) == hj - hj**2*dn/(a*a+dn/hsum),'D identity')
                hsum += power
                power *= s
                dn = power*zp-a*a*hsum
                if n == 1:
                    d1 = dn
                require(lower <= dn <= d1+cost,'D bounds')
                z = zp
                count += 1
    print('General rational finite-layer checks:',count)


def write_rows(path, names, rows):
    with open(path,'w',encoding='utf-8',newline='') as stream:
        w=csv.writer(stream,lineterminator='\n')
        w.writerow(names.split())
        w.writerows(rows)


def crossing_test(out):
    """Certify the first r < sqrt(3*eps), eps = 1/m, on both sides."""
    rows=[]
    for m in (10,100,1000,10000,100000,1000000):
        for sign in (-1,1):
            # z -> (2z+a)^2/(4sz) is increasing for z >= a/2.
            # With r0=4/5 and m>=10 the exact trajectory is increasing in z.
            v = w = floorq(Z0*BASE)
            n=0
            while 4*v <= m*BASE:
                require(4*w <= m*BASE and 4*m*v >= (2*m+sign)*BASE, 'crossing undecided')
                old_w=w
                lower=(4*m*v+(2*m+sign)*BASE)**2
                upper=(4*m*w+(2*m+sign)*BASE)**2
                v = lower//(16*v*(m+sign)**2)
                w = -((-upper)//(16*w*(m+sign)**2))
                n+=1
                require(n<=m,'depth guard')
            require(4*old_w<=m*BASE<4*v,'crossing bracket')
            with localcontext() as ctx:
                ctx.prec=50
                t=-(D(1)-D(sign)/2).ln()/(2*sign)
                leading=t*m
                corr=leading-D(m).ln()/4
                rows.append([sign,m,n,rounded(Q(old_w,BASE),12,True),rounded(Q(v,BASE),12),
                             leading,corr,n-leading,n-corr])
    write_rows(out/'crossings.csv','sign inv_epsilon first_layer prev_z_upper z_lower leading corrected diff_leading diff_corrected',rows)
    print('Certified first layers for r < sqrt(3*eps):',len(rows),'cases, m=10..10^6')



def diagnostics(out, constant):
    """Direct r updates with 64-digit Decimal. These comparisons are not interval proofs."""
    with localcontext() as ctx:
        ctx.prec=64
        c0 = as_decimal(constant)
        rows = []
        for x in map(D,[-4,-2,-1,0,1,2,4]):
            errors = []
            for n in (100,1000,10000,100000):
                f=(x/(2*n)).exp()
                c=(1+f)/3
                r=D(4)/5
                for _ in range(n):
                    r=f*r/(1+c*r*r)
                g=(x.exp()-1)/x if x else D(1)
                M=n*g
                z=3/(4*r*r)
                e=x.exp()*z-M-M.ln()/4-c0
                lead=(3*x.exp()/(4*M)).sqrt()
                corrected=(3*x.exp()/(4*(M+M.ln()/4+c0))).sqrt()
                require(abs(corrected/r-1) < abs(lead/r-1),'window correction')
                errors.append(abs(e))
                rows.append([x,n,f,r,lead,corrected,lead/r-1,corrected/r-1,e,n*e/D(n).ln()**2])
            require(all(a>b for a,b in zip(errors,errors[1:])), 'window diagnostic')
        write_rows(out/'window.csv','x n F r leading corrected rel_leading rel_corrected E nE_over_log2',rows)
        print('Scaling window diagnostics:',len(rows),'rows. Max relative errors at n=10000:',
              *(f'{max(abs(t[j]) for t in rows if t[1]==10000):.5E}' for j in (6,7)))
        rates=[]
        for eps in map(D,['0.1','0.05','0.02','0.01','0.005','0.002','0.001','0.0005','0.0002']):
            for sign in (-1,1):
                n=int(15/eps)
                f=1+sign*eps
                c=(f+1)/3
                star=(eps/c).sqrt() if sign==1 else D(0)
                q=(1-eps)/(1+eps) if sign==1 else f
                r=D(4)/5
                for _ in range(n):
                    r=f*r/(1+c*r*r)
                nxt=f*r/(1+c*r*r)
                ratio=(nxt-star)/(r-star)
                require(abs(ratio-q)<D('1e-11'),'asymptotic multiplier')
                amp=(r-star)/q**n
                scale=star/2 if sign==1 else (3*eps/2).sqrt()
                J=c0-(2*eps).ln()/4
                predicted=1-eps*(J-D('0.25')) if sign<0 else 1-2*eps*J
                scaled=(amp/scale-predicted)/(eps*eps.ln())**2
                require(abs(scaled)<1, 'amplitude diagnostic on this grid')
                rates.append([eps,sign,n,star,q,ratio,amp,amp/scale,predicted,scaled])
        write_rows(out/'rates.csv','epsilon sign n r_star q ratio amp_estimate relative_amplitude expansion normalized_residual',rates)
        print('Geometric-rate diagnostics:',len(rates),'rows. Max ratio error:',
              f'{max(abs(t[4]-t[5]) for t in rates):.5E}')


def plot(out, constant):
    """Figure uses floating point samples for display, not for the certificates."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib.font_manager as fm
    import numpy as np
    fonts={f.name for f in fm.fontManager.ttflist}
    jp=next((f for f in ('Noto Sans CJK JP','Noto Sans JP','Yu Gothic','Meiryo','Hiragino Sans','IPAexGothic') if f in fonts),None)
    def tr(ja,en):
        return ja if jp else en
    ink,blue,orange,teal,grey='#142C42','#285BA5','#B84918','#007B74','#576D7D'
    plt.rcParams.update({'font.family':['DejaVu Sans']+([jp] if jp else []),
        'font.size':12,'axes.labelsize':12,'axes.titlesize':14,'axes.titleweight':'bold',
        'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#AEC0CC',
        'axes.labelcolor':ink,'text.color':ink,'xtick.color':grey,'ytick.color':grey,
        'axes.axisbelow':True,'axes.unicode_minus':False,'legend.fontsize':10.5,
        'legend.frameon':False,'legend.handlelength':1.85,'legend.borderaxespad':.25,
        'pdf.fonttype':3,'xtick.minor.visible':False,'ytick.minor.visible':False})
    fig,ax=plt.subplots(2,2,figsize=(12.6,9.15))
    fig.subplots_adjust(left=.08,right=.977,top=.864,bottom=.084,hspace=.47,wspace=.225)
    fig.text(.035,.953,tr('線形 GAT の識別信号と臨界スケーリング','Linear GAT at the critical point'),size=20,weight='bold',va='center')
    fig.text(.965,.953,'PH4_0016     /     '+r'$r_0=4/5$',ha='right',va='center',color=grey,size=13)
    fig.add_artist(plt.Line2D([.035,.965],[.917,.917],transform=fig.transFigure,color='#CCD8DF',lw=1))
    titles=[tr('臨界点での減衰','Decay at criticality'),tr('線形項を引いた残差','After removing the linear term'),
            tr('臨界近傍のスケーリング','Scaling near the transition'),tr('臨界窓での最大相対誤差','Maximum relative error in the critical window')]
    for a,label,t in zip(ax.flat,'ABCD',titles):
        a.set_title(label+'    '+t,loc='left',pad=12)
        a.grid(which='major',color='#DFE6EB',linewidth=.75)
        a.tick_params(axis='both',which='major',length=3,pad=4)
    def values(f,N):
        r,c=.8,(f+1)/3
        y=np.empty(N)
        for k in range(N):
            r=f*r/(1+c*r*r)
            y[k]=r
        return y
    depth=tr('層数  ℓ','Depth  ℓ')
    n=np.unique(np.geomspace(1,100000,700).round().astype(int))
    r=values(1.,n[-1])[n-1]
    a=ax[0,0]
    a.loglog(n,r,color=blue,lw=2.55,label=r'$r_\ell$')
    a.loglog(n,2*r/(1+r),color=teal,lw=2.35,label=r'$1-\gamma_\ell$')
    a.axhline(.01,ls=(0,(3,3)),color=grey,lw=1.2)
    for k,col,ofs in [(7497,blue,(-57,-26)),(29697,teal,(-48,34))]:
        a.scatter([k],[.01],color=col,s=35,zorder=4,edgecolor='white')
        a.annotate(f'{k:,}',xy=(k,.01),xytext=ofs,textcoords='offset points',color=col,
                   weight='bold',size=11,arrowprops=dict(arrowstyle='-',color=col))
    a.set(xlim=(1,100000),ylim=(.0019,1.35),xlabel=depth,ylabel=tr('識別信号と群間の差','Signal and normalized gap'))
    a.legend(loc='upper right')
    a=ax[0,1]
    v=n+float(Z0)
    L=float(Z0)+np.log(v/float(Z0))/4
    U=float(Z0)+1/(4*float(Z0))+np.log((v-1)/float(Z0))/4
    a.set_xscale('log')
    a.fill_between(n,L,U,color='#B8E1DB',label=tr('有限層の上下界','Finite bounds'))
    a.plot(n,constant+np.log(n)/4,color=teal,lw=2.2,label=r'$C+\frac{1}{4}\log\ell$')
    ii=np.unique(np.linspace(0,len(n)-1,17).astype(int))
    a.plot(n[ii],.75/r[ii]**2-n[ii],ls='none',marker='o',ms=5,mec=ink,mfc='white',mew=1.2,label=tr('直接反復','Iteration'))
    a.set(xlim=(1,100000),xlabel=depth,ylabel=r'$z_\ell-\ell$',ylim=(1,4.5))
    a.legend(loc='upper left')
    a=ax[1,0]
    time=np.geomspace(.04,3.5,400)
    a.set_xscale('log')
    a.axhline(1,lw=1,color=grey,ls=(0,(3,3)))
    for sign,col in [(1,orange),(-1,blue)]:
        xx=sign*2*time
        a.plot(time,np.sqrt(xx/(-np.expm1(-xx))),lw=2.25,color=col,
               label=(r'$F=1+\varepsilon$' if sign>0 else r'$F=1-\varepsilon$'))
        for eps,mark in [(.02,'o'),(.002,'^'),(.0002,'s')]:
            inds=np.unique(np.rint(np.geomspace(.047,3.28,14)/eps).astype(int))
            y=values(1+sign*eps,inds[-1])[inds-1]
            a.plot(inds*eps,y*np.sqrt(4*inds/3),ls='none',marker=mark,mec=col,
                   mfc='white' if eps>.0002 else col,ms=5.7 if eps>.0002 else 3.3,mew=1.1)
    a.set(xlim=(.036,3.8),ylim=(0,2.87),xlabel=r'$t=\varepsilon\ell$',
          ylabel=r'$2\sqrt{\ell/3}\ r_\ell$')
    a.set_xticks([.05,.1,.2,.5,1,2,3],labels=['0.05','0.1','0.2','0.5','1','2','3'])
    a.legend(loc='upper left')
    a.text(.035,.105,r'$\varepsilon:\quad\circ\ 0.02\quad \triangle\ 0.002\quad \blacksquare\ 0.0002$',transform=a.transAxes,size=10,color=grey)
    a=ax[1,1]
    with open(out/'window.csv',encoding='utf-8') as fp:
        data=list(csv.DictReader(fp))
    nn=sorted({int(row['n']) for row in data})
    for field,label,col,mark in [('rel_leading',tr('主項のみ','Leading term'),grey,'o'),
                                 ('rel_corrected',tr('対数項と定数を加算','With log and constant'),teal,'D')]:
        errors=[max(abs(float(row[field])) for row in data if int(row['n'])==k) for k in nn]
        a.loglog(nn,errors,marker=mark,ms=6,lw=2.2,color=col,label=label)
    a.set(xlabel=depth,ylabel=tr('最大相対誤差','Max. relative error'),ylim=(1e-9,.13),xlim=(70,140000))
    a.text(.045,.075,r'$x=0,\ \pm1,\ \pm2,\ \pm4$',transform=a.transAxes,color=grey,size=10.5)
    a.legend(loc='upper right')
    for a in ax.flat:
        a.minorticks_off()
    fig.savefig(out/'PH4_0016_scaling.png',dpi=210,facecolor='white')
    fig.savefig(out/'PH4_0016_scaling.pdf',metadata={'CreationDate':None},facecolor='white')
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=Path('results'))
    parser.add_argument('--plot',action='store_true',help='also render the figure (matplotlib, numpy)')
    args=parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    print('PH4_0016 | exact arithmetic')
    matrix_test()
    finite_checks()
    cl,ch=critical_cert(args.out)
    crossing_test(args.out)
    print('PH4_0016 | numerical diagnostics, not interval bounds')
    diagnostics(args.out,(cl+ch)/2)
    if args.plot:
        plot(args.out,float((cl+ch)/2))
    print('PASS')


if __name__ == '__main__':
    main()
