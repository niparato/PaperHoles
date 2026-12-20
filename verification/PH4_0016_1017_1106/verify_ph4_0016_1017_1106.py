"""Independent checks for PaperHoles a6ede9b: PH4_0016, PH4_1017, PH4_1106.

Python 3.10+ standard library only. Run python verify_ph4_three.py
Optional source audit: python verify_ph4_three.py --barybind /path/to/BaryBind
Pinned BaryBind commit f2e055443e946361955823cdbe457f535bdf00ca.
Only reads local files. No network, no execution of the repository's code.
The accompanying paper gives the analytic proofs. A numerical grid is a check,
not a substitute for the proof on continuous supports.
"""
import argparse
import ast
from collections import Counter
from fractions import Fraction as Q
import hashlib
from itertools import product
from math import sqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O so verification assertions are enabled.")


def matrix_mul(a, b):
    return [[sum(x*y for x, y in zip(r, c)) for c in zip(*b)] for r in a]


def combine(a, b, f):
    return [[f(x,y) for x,y in zip(ra,rb)] for ra,rb in zip(a,b)]


def blocks(x, y):
    return [[x if i//2 == j//2 else y for j in range(4)] for i in range(4)]


def gat():
    p, q = Q(7,16), Q(1,16)
    a = blocks(p,q)
    x = [[1,2,2,0,0]]*2 + [[1,0,0,2,2]]*2
    k = [[Q(t,5) for t in row] for row in matrix_mul(x, list(zip(*x)))]
    assert k == blocks(Q(9,5), Q(1,5))
    aka = matrix_mul(matrix_mul(a,k),a)
    kk = combine(k,k,lambda u,v:u*v)
    update = combine(combine(k,aka,lambda u,v:u*v),
                     matrix_mul(matrix_mul(a,kk),a),lambda u,v:u+v)
    assert update == blocks(Q(103,20),Q(17,20))
    f = 2*(p*p-p*q+q*q)/(p+q)**2
    c = (p*p+q*q)/(p+q)**2
    r0 = Q(4,5)
    published = 2*(1+r0*f),2*(1-r0*f)
    assert published == (Q(83,20),-Q(3,20))
    assert (f-1)/c == Q(11,25)
    print("0016   eq.53:",update[0][0],update[0][2],"  eq.75-76:",*published)
    # On the boundary p^2+q^2 = 1/6 and pq = 1/24.
    u,v = k[0][0], k[0][2]
    first = lambda x,y: 4*(2*Q(1,6)*x*x+2*Q(1,24)*(x*y+y*y))
    assert (first(u,v), first(v,u)) == (Q(334,75),Q(94,75))
    r=float(r0)
    for _ in range(100_000):
        r /= 1+2*r*r/3
    print("       F=1: sqrt(l)*r_l at l=100000 =", round(sqrt(100000)*r,7))
    assert abs(sqrt(100000)*r - sqrt(3)/2) < 0.0001


def barycenter():
    # t uniform on [-1,1]. The square identity is checked coefficientwise.
    assert (1, 1-Q(1,2), Q(1,16)) == (1, 2*Q(1,4), Q(1,4)**2)
    Lstar, Lshared = 1-Q(1,4)*Q(1,3),1+Q(1,4)*Q(1,3)
    beta = Q(1,24)
    assert Q(9,16)**2 > 125*beta**2
    lhs,rhs = Q(1,2)**2,4*(Lstar-Lshared)/beta
    assert (Lstar,Lshared,lhs,rhs)==(Q(11,12),Q(13,12),Q(1,4),-16)
    print("1017 A true, shared, LHS, RHS:",Lstar,Lshared,lhs,rhs)
    # In B the continuous parts agree. An ordered coupling moves each atom.
    a,b = Q(32,3), Q(48,5)
    w = 2*Q(1,4)*(a-b)
    assert (Q(9)+Q(32,3)+13+15)/8 == Q(143,24)
    assert w**2 == Q(64,225)
    print("1017 B squared W1, RHS:", w**2, 0)

    # New family. Uniform part represented by symmetric grid points only
    # for sanity checks of the identities and the symmetry of r.
    grid = [Q(j,60) for j in range(-40,41)]
    atom_x = [Q(2,3),-Q(1,2)]
    def hr(x):
        return max(Q(1),abs(x)/(1-abs(x))),-max(-1,min(1,2*x))
    for group in (grid, atom_x):
        counts = Counter(hr(x)[1] for x in group)
        assert counts == Counter(-hr(x)[1] for x in group)
        for x in group:
            h,r=hr(x)
            assert h==1 or abs(r)==1
            assert r*h/(h+1)==-x
            assert 1<=h<=2 and abs(r)<=1
    assert Q(5,3)**2+4<9
    w_exact = 2*sum(atom_x,Q(0))/4
    eps = Q(1,288**2)
    beta = Q(1,27)
    gap_bound = Q(2,3)*eps
    dist_bound_sq = 2*gap_bound/beta
    rhs_bound = 4*gap_bound/beta
    assert dist_bound_sq == Q(1,48)**2
    assert w_exact==Q(1,12) and rhs_bound==Q(1,1152)
    assert (w_exact-Q(1,48))**2==Q(1,256)>rhs_bound
    print("1017 + unique barycenter: W1^2 lower vs sign-fixed RHS upper:",
          (w_exact-Q(1,48))**2, rhs_bound)


def entropy(rows, indexes):
    counts=Counter(tuple(row[i] for i in indexes) for row in rows)
    def exact_log(n):
        assert n>0 and n & (n-1)==0
        return n.bit_length()-1
    return exact_log(len(rows))-sum(Q(n,len(rows))*exact_log(n) for n in counts.values())


def info(rows, x, y, z=()):
    h=lambda indices:entropy(rows,indices)
    return h(x+z)+h(y+z)-h(z)-h(x+y+z)


def compare_pair(rows1,rows2,signal):
    # Each row is (theta, s2, s3, s4, s5). Action is fixed.
    obs=lambda rows: Counter(r[1:] for r in rows)
    assert obs(rows1)==obs(rows2)
    for rows,k in zip((rows1,rows2),(1,2)):
        big = info(rows,(0,),(1,))
        residual=info(rows,(0,),(1,),(2,3,4))
        one_step=info(rows,(1,),(2,),(0,))
        total=info(rows,(1,),(2,3,4))
        gap=info(rows,(1,),(3,4))
        assert (big,residual,one_step,total,gap)==(k,k,signal,signal,0)
        assert entropy(rows,(0,1,2))==entropy(rows,(1,2))
        print("1106   BIG, residual, abductive, sum, gap:",big,residual,one_step,total,gap)


def curiosity():
    # Original pair. theta is a deterministic function of the first symbol.
    seq=list(product(range(4),repeat=5))
    orig=lambda d:[(x//(4//d),(x,u),(u,v),(v,w),(w,z)) for x,u,v,w,z in seq]
    compare_pair(orig(2),orig(4),2)
    # New pair. Both priors are uniform on precisely the same eight labels.
    # The phase is fixed by position, so it can be suppressed when counting.
    left,right=[],[]
    for a,b,c,z,u,v,w,j in product(range(2),repeat=8):
        theta=(a,b,c)
        left.append((theta,(a,z,u),(b,c,u,v),(v,w),(w,j)))
        right.append((theta,(a,b,u),(z,c,u,v),(v,w),(w,j)))
    assert Counter(r[0] for r in left)==Counter(r[0] for r in right)
    compare_pair(left,right,1)

    # Theorem 4, finite example C. h3 implies the first test returned 1.
    prior={-1:Q(1,2),0:Q(1,3),**{i:Q(1,24) for i in range(1,5)}}
    after={i:2*p for i,p in prior.items() if i>=0}
    def py(theta,y):
        if theta==-1:
            return Q(3,4) if y==0 else Q(1,16)
        if y==0:
            return Q(1,4)
        return Q(3,16) if theta==0 else Q(3,4)*int(theta==y)
    def pred(pi,y):
        return sum(pi[i]*py(i,y) for i in pi)
    dl=big=wrong=right_gap=Q(0)
    for y in range(5):
        q=pred(after,y)
        L={i:py(i,y)/q for i in after}
        assert set(L.values())<={0,1,4}
        mean=sum(after[i]*L[i]**2 for i in after)
        assert mean in (1,2)
        logmean=Q(int(mean==2))
        meanlog=sum(after[i]*L[i]*2 for i in after if L[i]==4)
        big+=q*meanlog
        dl+=q*logmean
        wrong+=pred(prior,y)*(logmean-meanlog)
        right_gap+=q*(logmean-meanlog)
    assert (dl,big,wrong,right_gap)==(Q(3,4),Q(1,2),Q(1,6),Q(1,4))
    assert dl==big+right_gap
    print("1106 C LHS, printed RHS, corrected RHS:",dl,big+wrong,big+right_gap)
    for n in [1,2,4,8,16,32,64]:
        m=2**(n+1)
        w=Q(1,m-1)
        assert (1-w)+w*m==2
        # New D variant. The predictive marginal is exactly uniform.
        m,w=4**n,Q(1,2**n)
        assert (1-w)/m+w/m==Q(1,m)
        assert 1-w+w*m==1+2**n-w
        assert 1-w+w*m>2**n
        if n in (4,16,64):
            print("1106 + n =",n,"BIG =",2*n*w,"reward >",n,"bits")


def static_checks(repo):
    # No imports from the repo. Pin the audited control flow by file digest.
    files={
        "model/barybind.py":"97646a11d684ba9e64b2792f54a6be8b46afe5b5306aaa6cfd45e751529ee57e",
        "utils/pipeline.py":"697ef60a2c2b9ece7625a2255c3aec3069edacce46c7d72c13ab8b5957474508",
        "utils/distributed.py":"27e3cd93a71c17290d500808c6283217437d640ac26860d92740d87a05e5b324",
        "model/general_module.py":"66a0c24de971999773d1a283cde5fcb9ac9cebd2bd143083e314674260aa74ac",
    }
    trees={}
    for path,want in files.items():
        raw=(repo/path).read_bytes().replace(b'\r\n',b'\n')
        assert hashlib.sha256(raw).hexdigest()==want, "Source mismatch: "+path
        trees[path]=ast.parse(raw)
    model=trees["model/barybind.py"]
    pipeline=trees["utils/pipeline.py"]
    def statement(tree,number):
        return next(n for n in ast.walk(tree) if isinstance(n,ast.stmt) and n.lineno==number)
    def normalized(node):
        return ast.dump(node,include_attributes=False)
    for i in (269,270,271,272,273):
        a=ast.unparse(statement(model,i)).replace("feat_t","feat_b")
        assert a==ast.unparse(statement(model,i+7))
    for i in (428,431,434,437):
        assert statement(model,i).value.func.id=='concat_all_gather'
    gather=statement(trees["utils/distributed.py"],51)
    assert any(ast.unparse(n)=='torch.no_grad()' for n in gather.decorator_list)
    assert ast.unparse(statement(model,518).value).endswith(".detach()")
    keys=[statement(model,i).targets[0].slice.value for i in (641,643,645,647,649)]
    for i in (47,64):
        comp=statement(pipeline,i).value.args[0]
        condition=comp.generators[0].ifs[0]
        assert normalized(condition)==normalized(ast.parse("'loss_pot' not in k",mode='eval').body)
        assert [k for k in keys if 'loss_pot' not in k]==['loss_itc','loss_itm','loss_area']
    for i in (49,66):
        assert statement(pipeline,i).value.args[0].value=='loss_pot'
    print("BaryBind source matched. Main loss keys:",[k for k in keys if 'loss_pot' not in k])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--barybind',type=Path,help="Optional local checkout at the pinned SHA")
    args=parser.parse_args()
    gat()
    barycenter()
    curiosity()
    if args.barybind:
        static_checks(args.barybind)
    else:
        print("Optional source checks skipped. Pass --barybind to include them.")
    print("PASS")

