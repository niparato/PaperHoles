"""Independent exact checks for PH1_126, PH1_128 and PH1_133.

Run with Python 3 and sympy. No network access is used.
"""
from collections import deque
from itertools import combinations
import json
from pathlib import Path
import sympy as S


def altruism():
    g = S.Rational(1, 2)
    e = S.E
    policies = [(S.Rational(1,2),)*2,
                (1/(e+1), e/(e+1)), (e/(e+1), 1/(e+1))]
    rewards = [[[0,0],[0,0]], [[1,0],[0,1]], [[0,1],[1,0]]]
    rbar = [tuple(S.simplify((1-p[s])*r[s][0] + p[s]*r[s][1])
                  for s in range(2)) for p,r in zip(policies,rewards)]
    assert rbar == [(S.Integer(0), S.Integer(0)), (e/(1+e),)*2, (e/(1+e),)*2]

    def T(a,p):
        return S.Matrix([[1-(a+p[s])/2,(a+p[s])/2] for s in range(2)])

    def matrix(p,q,literal=False):
        I = S.eye(2)
        return (I-g*T(0,p)).row_join(I-g*T(0,q)).col_join(
            (I-g*T(1,p)).row_join(I-(1 if literal else g)*T(1,q)))

    ranks = []
    for i in range(3):
        j,k = [x for x in range(3) if x != i]
        A = matrix(policies[j],policies[k])
        assert S.simplify(A.det()) == 0
        minors = [S.simplify(A.extract(r,c).det())
                  for r in combinations(range(4),3) for c in combinations(range(4),3)]
        nz = next(x for x in minors if x != 0)
        literal_det = S.simplify(matrix(policies[j],policies[k],True).det())
        ranks.append({'agent':i+1,'corrected_rank':3,'nonzero_minor':str(nz),
                      'literal_determinant':str(literal_det)})
    # Exact best-response identities: V_i is constant in state, hence future
    # value and the partner's expected intrinsic reward shift both actions equally.
    qre_checks=[]
    for i,j in [(i,j) for i in range(3) for j in range(3) if i != j]:
        lam=S.symbols('lambda',real=True)
        Zi=S.Integer(2) if i == 0 else 1+e
        V=2*(S.log(Zi)+lam*rbar[j][0])
        for s in range(2):
            Q=[rewards[i][s][a]+lam*rbar[j][s]+g*V for a in (0,1)]
            ratio=S.simplify(S.exp(Q[1]-Q[0]))
            intended=S.simplify(policies[i][s]/(1-policies[i][s]))
            assert S.simplify(ratio-intended)==0
        qre_checks.append([i+1,j+1])
    # Zero-sum common state-only shift cancels pointwise for every joint action.
    for i,j in [(i,j) for i in range(3) for j in range(3) if i != j]:
        for s in range(2):
            for a in range(2):
                for b in range(2):
                    assert (rewards[i][s][a]+s)-(rewards[j][s][b]+s) == rewards[i][s][a]-rewards[j][s][b]
    # Supplementary literal-print counterexample (separate from the record):
    # r_i=0 for all i gives uniform QRE for every lambda. The printed matrix
    # with the single missing gamma has rank 3 even though the intended one has 2.
    p=(S.Rational(1,2),)*2
    literal=matrix(p,p,True)
    assert literal.rank()==3
    assert literal[:3,:3].det()==-S.Rational(1,16)
    return {'rbar':[[str(x) for x in row] for row in rbar],
            'record_ranks':ranks,'qre_identities_for_arbitrary_lambda':qre_checks,
            'zero_sum_shift_cancellation':True,
            'supplementary_literal_matrix':[[str(x) for x in row] for row in literal.tolist()],
            'supplementary_literal_rank':literal.rank(),
            'supplementary_literal_minor':str(literal[:3,:3].det())}


def stationary():
    q=S.Rational(1,16)
    P=S.Matrix([[1-q,q,0],[1-q,0,q],[S.Rational(1,2),0,S.Rational(1,2)]])
    Pr=S.Matrix([[0,1,0],[0,0,1],[S.Rational(1,2),0,S.Rational(1,2)]])
    def stationary_vector(T):
        vec=S.Matrix(S.symbols('m:'+str(T.rows)))
        sol=S.solve(list(T.T*vec-vec)+[sum(vec)-1],list(vec))
        return vec.subs(sol)
    mu=stationary_vector(P); mur=stationary_vector(Pr)
    assert mu == S.Matrix([128,8,1])/137
    assert mur == S.Matrix([1,1,2])/4
    rhs=min(mur)*S.Rational(1,5)**2
    assert mu[2] < rhs
    primitive_power=next(k for k in range(1,20) if all(x>0 for x in Pr**k))
    vals=[]
    for L in (2,3,4,5):
        Z=sum(q**i for i in range(L))+2*q**L
        tail=S.simplify(2*q**L/Z)
        rhs=S.Rational(1,L+2)/25
        assert tail<rhs
        vals.append({'L':L,'tail_probability':str(tail),'claimed_bound':str(rhs)})
    return {'mu':list(map(str,mu)),'mu_reference':list(map(str,mur)),
            'lhs':str(mu[2]),'rhs':str(S.Rational(1,100)),
            'reference_positive_power':primitive_power,'longer_chains':vals}


def corridor():
    V={(x,0) for x in range(-6,19)} | {(0,1),(0,2),(7,1),(7,2)}
    V|={(-6,y) for y in range(-5,1)}|{(18,y) for y in range(-5,1)}|{(x,-5) for x in range(-6,19)}
    adj={v:[w for w in V if abs(v[0]-w[0])+abs(v[1]-w[1])==1] for v in V}
    assert all(len(adj[(x,0)])==2 for x in range(1,7))
    assert len(adj[(0,0)])==len(adj[(7,0)])==3
    starts=[(-6,0),(8,0),(18,0)]; goals=[(7,2),(0,2),(0,1)]
    exits=[(7,0),(0,0),(0,0)]
    def bfs(start,goal,forbidden=frozenset()):
        queue=deque([(start,[start])]); seen={start}
        while queue:
            v,path=queue.popleft()
            if v==goal:return path
            for w in adj[v]:
                if w not in seen and w not in forbidden:
                    seen.add(w);queue.append((w,path+[w]))
        return None
    root=[bfs(s,g) for s,g in zip(starts,goals)]
    costs=[len(p)-1 for p in root]
    arrival=[len(bfs(s,x))-1 for s,x in zip(starts,exits)]
    bypass=[len(bfs(s,x,{(z,0) for z in range(1,7)}))-1 for s,x in zip(starts,exits)]
    assert costs==[15,10,19] and arrival==[13,8,18] and bypass==[45,50,40]
    def conflicts(paths):
        out=[]
        def at(i,t):return paths[i][min(t,len(paths[i])-1)]
        for t in range(max(map(len,paths))):
            for i,j in combinations(range(len(paths)),2):
                if at(i,t)==at(j,t):out.append(['vertex',i+1,j+1,t,at(i,t)])
                if t and at(i,t-1)==at(j,t) and at(i,t)==at(j,t-1):out.append(['edge',i+1,j+1,t])
        return out
    root_conf=conflicts(root)
    assert root_conf==[['vertex',1,2,7,(1,0)],['vertex',1,3,12,(6,0)]]
    # Explicit collision-free witness, not an optimizer-dependent path.
    pa1=[(x,0) for x in range(-6,0)]+[(-1,0)]*3+[(x,0) for x in range(0,8)]+[(7,1),(7,2)]
    pa2=[(x,0) for x in range(8,-1,-1)]+[(0,1),(0,2)]
    pa3=[(x,0) for x in range(18,7,-1)]+[(8,0)]*6+[(x,0) for x in range(7,-1,-1)]+[(0,1)]
    plans=[pa1,pa2,pa3]
    for i,path in enumerate(plans):
        assert path[0]==starts[i] and path[-1]==goals[i]
        assert all(w==v or w in adj[v] for v,w in zip(path,path[1:]))
    assert conflicts(plans)==[]
    witness_cost=[len(p)-1 for p in plans]
    assert witness_cost==[18,10,25]
    end=[max(min(bypass[0]-1,arrival[j]+7) for j in (1,2))]
    end += [min(bypass[j]-1,arrival[0]+7) for j in (1,2)]
    assert end==[25,20,20]
    witness_arrival=[p.index(x) for p,x in zip(plans,exits)]
    assert witness_arrival==[16,8,24]
    assert witness_arrival[0]<=end[0] and witness_arrival[1]<=end[1]
    lower_left=end[0]+1+2+costs[1]+costs[2]
    lower_right=costs[0]+end[1]+1+2+end[2]+1+1
    assert sum(witness_cost)==53 < min(lower_left,lower_right)==57
    return {'degrees_internal':[len(adj[(x,0)]) for x in range(1,7)],
            'root_costs':costs,'root_exit_arrivals':arrival,'bypass_exit_arrivals':bypass,
            'root_conflicts':root_conf,'range_ends':end,'witness_costs':witness_cost,
            'witness_exit_arrivals':witness_arrival,'witness_conflicts':conflicts(plans),
            'child_lower_bounds':[lower_left,lower_right],
            'witness_paths':plans}


if __name__=='__main__':
    result={'PH1_126':altruism(),'PH1_128':stationary(),'PH1_133':corridor()}
    output=Path(__file__).with_name('results_c.json')
    output.write_text(json.dumps(result,indent=2,ensure_ascii=False))
    print(json.dumps(result,indent=2,ensure_ascii=False))
