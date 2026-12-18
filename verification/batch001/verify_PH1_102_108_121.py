"""Independent exact checks for batch 1, PH1_102/108/121.

Only the Python standard library is required. All arithmetic is rational.
This checks counterexamples, not the entire published algorithms.
"""
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path


def affine_utility(vector, x):
    return x * vector[0] + (1-x) * vector[1]


def verify_102():
    # Row player reward; column player reward, action order a,b.
    r1 = [[(2,0),(1,0)],[(0,1),(0,2)]]
    r2 = [[(2,0),(0,1)],[(1,0),(0,2)]]
    # Opponent threshold at 1/2 under independent uniform private types.
    expected_vectors = []
    differences = []
    for i, rewards in enumerate([r1,r2]):
        v = []
        for own in range(2):
            pairs = [rewards[own][j] if i == 0 else rewards[j][own] for j in range(2)]
            v.append(tuple(sum(F(p[k],2) for p in pairs) for k in range(2)))
        expected_vectors.append(v)
        d0=affine_utility(v[0],F(0))-affine_utility(v[1],F(0))
        d1=affine_utility(v[0],F(1))-affine_utility(v[1],F(1))
        differences.append((d0,d1-d0))
        assert d0 == -F(3,2) and d1 == F(3,2)
    # Integral of x*v0 + (1-x)*v1 over a uniform type interval.
    def integrate(v, lo, hi):
        return v[1]*(hi-lo) + F(v[0]-v[1],2)*(hi*hi-lo*lo)
    other_contribution = []
    for own in range(2):
        # Other plays b on [0,1/2], a on (1/2,1].
        other_contribution.append(integrate(r2[own][1],F(0),F(1,2))+
                                  integrate(r2[own][0],F(1,2),F(1)))
    assert other_contribution == [F(9,8),F(9,8)]
    return dict(expected_vectors=expected_vectors,
                payoff_difference_intercept_slope=differences,
                threshold=F(1,2),other_social_payoff=other_contribution)


def verify_108():
    # Joint actions: agent 1 L/R, agent 2 S/H; next-state c1/c2/neither.
    transition = {
        (0,0):(F(1,10),F(1,10),F(4,5)),
        (1,0):(F(1,10),F(1,10),F(4,5)),
        (0,1):(F(4,5),F(1,10),F(1,10)),
        (1,1):(F(1,10),F(4,5),F(1,10)),
    }
    sigma = [(F(3,4),F(1,4)),(F(1,3),F(2,3))]
    assert all(sum(p) == 1 and min(p)>0 for p in transition.values())
    pure=[(F(1),F(0)),(F(0),F(1))]
    result={}
    for name,event in [('c1',(0,)),('c2',(1,)),('union',(0,1))]:
        v={}
        for mask in range(4):
            choices=[ [sigma[i]] if mask & (1<<i) else pure for i in range(2)]
            totals=[]
            for s1,s2 in product(*choices):
                totals.append(sum(s1[a]*s2[b]*sum(transition[a,b][e] for e in event)
                                  for a,b in product(range(2),repeat=2)))
            v[mask]=min(totals)
        shapley=[((v[1]-v[0])+(v[3]-v[2]))/2,
                 ((v[2]-v[0])+(v[3]-v[1]))/2]
        result[name]={'v_empty_1_2_all':[v[i] for i in range(4)],'D':shapley}
    assert result['c1']['D'][0] > result['union']['D'][0]
    assert result['union']['D'][1] > result['c1']['D'][1]+result['c2']['D'][1]
    assert result['union']['D'][0] != result['c1']['D'][0]+result['c2']['D'][0]
    assert max(sum(p[:2]) for p in transition.values()) == F(9,10)
    return result


def verify_121():
    # Each tuple is (product molecule, set of reactants, cost vector).
    reactions={
        'RA':('t',frozenset(['b']),(F(9),F(9))),
        'R0':('t',frozenset(['m1','m2']),(F(1),F(1))),
        'R1':('m1',frozenset(['m3']),(F(1),F(2))),
        'R2':('m2',frozenset(['m3']),(F(2),F(1))),
        'R3':('m3',frozenset(['m4']),(F(3),F(3))),
        'R4':('m4',frozenset(['b']),(F(1),F(1))),
    }
    bb={'b'}
    def plus(*vs):return tuple(sum(v[k] for v in vs) for k in range(2))
    def minus(x,y):return tuple(x[k]-y[k] for k in range(2))
    def cmin(vs):return tuple(min(v[k] for v in vs) for k in range(2))
    def routes(m,active=frozenset()):
        assert m not in active, 'cycle'
        if m in bb:return {frozenset()}
        out=set()
        for r,(p,ch,c) in reactions.items():
            if p != m:continue
            for subroutes in product(*(routes(child,active|{m}) for child in sorted(ch))):
                out.add(frozenset([r]).union(*subroutes))
        return out
    def cost(rs):return plus(*(reactions[r][2] for r in rs)) if rs else (F(0),F(0))
    all_routes=routes('t')
    pareto=[r for r in all_routes if not any(cost(q)!=cost(r) and all(a<=b for a,b in zip(cost(q),cost(r))) for q in all_routes)]
    assert len(pareto)==1 and cost(pareto[0])==(8,8)
    def state(expanded,vm):
        def pn_m(m):
            if m in bb:return (F(0),F(0))
            if m not in expanded:return vm[m]
            return cmin([pn_r(r) for r,(p,ch,c) in reactions.items() if p==m])
        def pn_r(r):
            p,ch,c=reactions[r]
            return plus(c,*(pn_m(m) for m in ch))
        mol={'t'}; present={}
        for r,(p,ch,c) in reactions.items():
            if p in expanded:present[r]=(p,ch,c);mol |= set(ch)
        bounds={'t':pn_m('t')}
        todo=set(mol)-{'t'}
        for _ in range(len(mol)+1):
            for m in list(todo):
                parents=[r for r,(p,ch,c) in present.items() if m in ch]
                if parents and all(present[r][0] in bounds for r in parents):
                    bounds[m]=cmin([plus(minus(pn_r(r),pn_m(present[r][0])),bounds[present[r][0]]) for r in parents])
                    todo.remove(m)
        assert not todo
        return {'pn_m':{m:pn_m(m) for m in sorted(mol)},
                'pn_r':{r:pn_r(r) for r in present},
                'bounds':bounds,
                'frontier':sorted(mol-set(expanded)-bb)}
    molecules={'t','m1','m2','m3','m4','b'}
    vm_exact={m:cmin([cost(r) for r in routes(m)]) for m in molecules}
    root_only=state({'t'},vm_exact)
    assert root_only['frontier']==['m1','m2']
    assert all(root_only['bounds'][m]==(12,12) for m in root_only['frontier'])
    assert all(all(x<y for x,y in zip(cost({'RA'}),root_only['bounds'][m])) for m in root_only['frontier'])
    zeros=state({'t','m1','m2','m3'},{m:(F(0),F(0)) for m in molecules})
    assert zeros['frontier']==['m4'] and zeros['bounds']['m4']==(10,10)
    return {'minimal_complete_routes':{','.join(sorted(r)):cost(r) for r in all_routes},
            'exact_vm':vm_exact,'root_only_exact_vm':root_only,
            'zero_vm_later':zeros,
            'tree_unfolded_cost':plus(reactions['R0'][2],reactions['R1'][2],reactions['R2'][2],
                                       reactions['R3'][2],reactions['R3'][2],reactions['R4'][2],reactions['R4'][2])}


if __name__=='__main__':
    out={'PH1_102':verify_102(),'PH1_108':verify_108(),'PH1_121':verify_121()}
    text=json.dumps(out,default=str,ensure_ascii=False,indent=2)
    Path(__file__).with_name('results_102_108_121.json').write_text(text+'\n')
    print(text)
