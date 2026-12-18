"""Independent exact audit, intermediate script for PH1_142 and PH1_222."""
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import sympy as s

out = {}
# PH1_142: solve piecewise convex recognition loss, without using reported V.
Q = {(0, 0): F(10), (0, 1): F(0), (1, 0): F(0), (1, 1): F(9)}
def recognize(g):
    breaks = sorted(set(Q.values()))
    candidates = set(breaks)
    for left, right in zip([None] + breaks, breaks + [None]):
        probe = right - 1 if left is None else left + 1 if right is None else (left + right) / 2
        active = [Q[g]] + [val for a, val in Q.items() if a != g and val > probe]
        v = sum(active) / len(active)
        if (left is None or v >= left) and (right is None or v <= right): candidates.add(v)
    def loss(v):
        return (v-Q[g])**2 + sum(max(F(0), val-v)**2 for a,val in Q.items() if a != g)
    v = min(candidates, key=loss)
    qr = {a: v if a == g else min(v,val) for a,val in Q.items()}
    ar = {a for a,val in qr.items() if val >= v-F(1,20)}
    return v, loss(v), qr, ar
g = (0,1)
steps = []
for k in range(6):
    v,loss,qr,ar = recognize(g)
    # Additivity fixes the fourth entry once three values have been fitted exactly.
    assert len(ar) == 3
    omitted = next(iter(set(Q)-ar))
    qt = {a:Q[a] for a in ar}
    qt[omitted] = qt[(0,0)] + qt[(1,1)] - qt[(1-omitted[0],1-omitted[1])]
    assert qt[(0,0)]+qt[(1,1)] == qt[(0,1)]+qt[(1,0)]
    assert sum((qt[a]-Q[a])**2 for a in ar) == 0
    ng = max(qt,key=qt.get)
    assert sum(val == qt[ng] for val in qt.values()) == 1
    # Explicit additive utilities q1(i)=Q(i,0)-Q(0,0), q2(j)=Q(0,j).
    q1 = [qt[(i,0)]-qt[(0,0)] for i in [0,1]]
    q2 = [qt[(0,j)] for j in [0,1]]
    assert ng == (max(range(2),key=q1.__getitem__), max(range(2),key=q2.__getitem__))
    # The recognition function is realizable with nonnegative lambda coefficients.
    prevq1,prevq2 = ([F(1),F(0)],[F(0),F(1)]) if k == 0 else (pq1,pq2)
    for a in Q:
        deficits = [max(prevq1)-prevq1[a[0]], max(prevq2)-prevq2[a[1]]]
        if a == g:
            assert sum(deficits) == 0 and qr[a] == v
        else:
            assert sum(deficits) > 0
            lam = (v-qr[a])/sum(deficits)
            assert lam >= 0 and v-lam*sum(deficits) == qr[a]
    steps.append({'old_g':g,'V':str(v),'unweighted_Lr':str(loss),'Ar':sorted(ar),
                  'Qtot':[[str(qt[(i,j)]) for j in range(2)] for i in range(2)],'new_g':ng})
    pq1,pq2 = q1,q2
    g=ng
out['PH1_142']=steps

# PH1_222: construct a complete four-state kernel realizing the supplied expression.
# This is a completion of the omitted kernel, not a claim to have retrieved the old script.
xi,zeta,eta,beta = s.symbols('xi zeta eta beta',real=True)
half = s.Rational(1,2)
r = s.Matrix([0,0,0,2])
rows1 = [s.Rational(1,4)+zeta-2*eta, s.Rational(5,16)-3*zeta/4+eta, s.Rational(7,16)-zeta/4+eta]
rows2 = [s.Rational(1,4)+zeta+2*eta, s.Rational(5,16)-3*zeta/4-2*eta, s.Rational(7,16)-zeta/4]
assert s.simplify(sum(rows1)-1)==s.simplify(sum(rows2)-1)==0
vertex_values=[]
for zz,ee in product([0,s.Rational(1,8)],[-s.Rational(1,16),s.Rational(1,16)]):
    for row in [rows1,rows2]:
        vals=[c.subs({zeta:zz,eta:ee}) for c in row]
        assert min(vals)>=0 and sum(vals)==1
        vertex_values += vals
mix=[s.expand(beta*a+(1-beta)*b) for a,b in zip(rows1,rows2)]
P=s.Matrix([[1-xi,xi,0,0],[0,*mix],[0,0,1,0],[0,0,0,1]])
V=(s.eye(4)-half*P).inv()*r
V=V.applyfunc(s.factor)
rho=V[0]
target=xi*(7-4*zeta+16*beta*eta)/((1+xi)*(7-4*zeta-8*eta+16*beta*eta))
assert s.factor(rho-target)==0
gap=s.factor(rho.subs(beta,0)-rho.subs(beta,1))
assert s.factor(gap-128*xi*eta**2/((1+xi)*(7-4*zeta-8*eta)*(7-4*zeta+8*eta)))==0
pts=[{xi:0,zeta:0,eta:0},{xi:half,zeta:s.Rational(1,8),eta:0}]
endpoint_values=[s.factor(rho.subs(p)) for p in pts]
row_derivatives={name:[s.factor(s.diff(V[i],var).subs(p)*scale) for p in pts]
                 for name,i,var,scale in [('s0',0,xi,half),('s1',1,zeta,s.Rational(1,8))]}
assert endpoint_values==[0,s.Rational(1,3)]
assert row_derivatives=={'s0':[half,s.Rational(2,9)],'s1':[0,0]}
witness={xi:half,zeta:0,eta:s.Rational(1,16)}
witness_values=[s.factor(rho.subs(witness).subs(beta,b)) for b in [1,0]]
assert witness_values==[s.Rational(16,45),s.Rational(14,39)]
assert s.factor(gap.subs(witness))==s.Rational(2,585)

# The supplied complete three-state example.
lam=s.symbols('lambda',real=True)
a1=s.Matrix([[lam/2,s.Rational(3,4)-3*lam/4,s.Rational(1,4)+lam/4]])
a2=s.Matrix([[0,s.Rational(3,4)-5*lam/12,s.Rational(1,4)+5*lam/12]])
for l in [0,1]:
    for row in [a1,a2]:
        vals=list(row.subs(lam,l)); assert min(vals)>=0 and sum(vals)==1
mixed=beta*a1+(1-beta)*a2
P3=s.Matrix([list(mixed),[0,1,0],[0,0,1]])
V3=(s.eye(3)-half*P3).inv()*s.Matrix([0,0,1])
rho3=s.factor(V3[0]); d=s.factor(s.diff(rho3,lam))
gap3=s.factor(rho3.subs(beta,0)-rho3.subs(beta,1))
assert s.factor(rho3-(3+(5-2*beta)*lam)/(3*(4-beta*lam)))==0
assert s.factor(gap3-5*lam*(1-lam)/(12*(4-lam)))==0
out['PH1_222']={
 'completion_rows_s1_a1':list(map(str,rows1)), 'completion_rows_s1_a2':list(map(str,rows2)),
 'min_row_component_at_vertices':str(min(vertex_values)), 'V4':list(map(str,V)),
 'rho4':str(rho), 'dominance_gap4':str(gap), 'endpoint_values4':list(map(str,endpoint_values)),
 'directional_derivatives4':{k:list(map(str,v)) for k,v in row_derivatives.items()},
 'witness_values4_beta1_beta0':list(map(str,witness_values)),
 'rho3':str(rho3),'drho3':str(d),'dominance_gap3':str(gap3),
 'derivative_at_lambda1':str(s.factor(d.subs(lam,1))),
 'derivative_at_lambda0':str(s.factor(d.subs(lam,0))),
 'witness_gap3_lambda_half':str(gap3.subs(lam,half))}
dest=Path(__file__).with_name('verification_142_222.json')
dest.write_text(json.dumps(out,ensure_ascii=False,indent=2))
print(json.dumps(out,ensure_ascii=False,indent=2))
