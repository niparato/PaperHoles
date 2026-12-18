"""Independent audit of PH1_141 and a fully specified completion of PH1_161.

The submitted PH1_161 record omits its transition and reward arrays. We do not
claim to have recovered those arrays. Instead we preserve beta, x, the three
listed midpoint residuals, and all three listed pseudo-policies, and construct
a valid POMDP with exactly the same Bellman equations at that x. Its coefficient
map has rank 9. Every certificate below is checked with exact SymPy arithmetic.
"""
import json
from pathlib import Path
import sympy as s

R = s.Rational
out = {}

# PH1_141: derive both the sampled score and Hessian from the two-point RKHS.
G = s.diag(1, 4)
half = R(1, 2)
scores = [s.Matrix([half, -half]), s.Matrix([-half, half])]
rewards = [1, -1]
gradient_coeff = sum((rewards[i] * scores[i] / 2 for i in range(2)), s.zeros(2, 1))
v = G * gradient_coeff
score_cov = scores[0] * scores[0].T
true_hessian_coeff = sum((rewards[i] * (scores[i] * scores[i].T - score_cov) / 2 for i in range(2)), s.zeros(2))
assert v == s.Matrix([half, -2])
assert true_hessian_coeff == s.zeros(2)
paper_b = sum((rewards[i] * G * scores[i] for i in range(2)), s.zeros(2, 1))
paper_c = sum((G * scores[i] for i in range(2)), s.zeros(2, 1))
paper_H = (paper_b * paper_c.T - sum(rewards) * G * score_cov * G) / 2
assert paper_H == s.zeros(2)
beta = s.Integer(3)
def cubic(P, a):
    return s.simplify((v.T * a)[0] + beta / 6 * (a.T * P * a)[0] ** R(3, 2))
def minimizer(P):
    q = s.sqrt((v.T * P.inv() * v)[0])
    return s.simplify(-s.sqrt(2 / (beta * q)) * P.inv() * v)
a6, a7 = minimizer(G), minimizer(s.eye(2))
for P, a in [(G, a6), (s.eye(2), a7)]:
    assert s.simplify(v + beta / 2 * s.sqrt((a.T * P * a)[0]) * P * a) == s.zeros(2, 1)
assert s.N(cubic(G, a7)) > 0
# sigma''' = u(1-6u), u=p(1-p) in [0,1/4]; its extrema are 0,1/24,-1/8.
u = s.symbols('u', real=True)
sigma3 = u * (1 - 6*u)
assert sigma3.subs(u, R(1, 12)) == R(1, 24)
assert sigma3.subs(u, R(1, 4)) == -R(1, 8)
L = 5 * s.sqrt(5) / 4
assert L**2 == R(125, 16) < beta**2
out['PH1_141'] = {
    'gradient_pairings': list(map(str, v)), 'hessian': str(paper_H),
    'alpha6': list(map(str, a6)), 'alpha7': list(map(str, a7)),
    'F6_alpha6_exact': str(cubic(G, a6)), 'F6_alpha6': float(cubic(G, a6)),
    'F6_alpha7_exact': str(cubic(G, a7)), 'F6_alpha7': float(cubic(G, a7)),
    'Hessian_Lipschitz': str(L),
}

# PH1_161: fully specified completion; state/observation/action ordering 0,1,2.
B = s.Matrix([[1,1,2],[2,1,1],[1,2,1]]) / 4
x = s.Matrix([R(7,2), R(7,2), 4])
gamma = half
Cs = [s.Matrix(z) for z in [
    [R(7,32), -R(11,32), -R(1,4)],
    [-R(1,4), R(9,16), -R(1,4)],
    [R(7,32), R(21,32), R(1,4)],
]]
Q = s.Matrix(3, 3, lambda st, a: x[st] + Cs[a][st] - sum(Cs[j][st] for j in range(3) if j != a))
alpha = [[[s.Integer(sp == a) for sp in range(3)] for a in range(3)] for st in range(3)]
reward = s.Matrix(3, 3, lambda st, a: Q[st,a] - gamma*x[a])
assert B.det() == R(1,16)
for st in range(3):
    assert sum(B[st,j] for j in range(3)) == 1
    for a in range(3):
        assert sum(alpha[st][a]) == 1
        assert Q[st,a] == reward[st,a] + gamma*sum(alpha[st][a][sp]*x[sp] for sp in range(3))

# Paper Eq.(5)-(6), full 12x9 coefficient map; no rank inferred numerically.
As = [s.Matrix(3, 3, lambda st, sp: -gamma*alpha[st][a][sp]*B[st,o]) for o in range(3) for a in range(3)]
bs = [s.Matrix([reward[st,a]*B[st,o] for st in range(3)]) for o in range(3) for a in range(3)]
T = s.Matrix.hstack(*(s.Matrix(list(A)).col_join(b) for A,b in zip(As,bs)))
assert T.shape == (12,9) and T.rank() == 9

pols = [s.Matrix(z) for z in [
    [-R(76,435),R(76,435),1, R(47,435),R(388,435),0, 1,0,0],
    [R(164,1305),R(1141,1305),0, 0,1,0, R(527,1305),-R(527,1305),1],
    [R(29,144),R(1,15),R(527,720), R(527,1440),1,-R(527,1440), 0,0,1],
]]
M = s.Matrix(3,9,lambda st,j:B[st,j//3]*Q[st,j%3])
normalization = s.Matrix(3,9,lambda o,j:s.Integer(o == j//3))
A = M.col_join(normalization)
f = x.col_join(s.ones(3,1))
box_witnesses = []
for i,p in enumerate(pols):
    assert A*p == f
    other = [3*o+a for o in range(3) for a in range(3) if a != i]
    assert all(0 <= p[j] <= 1 for j in other)
    assert any(p[3*o+i] < 0 for o in range(3))
    B0 = s.eye(3)+sum((As[3*o+i] for o in range(3)),s.zeros(3))
    c0 = sum((bs[3*o+i] for o in range(3)),s.zeros(3,1))
    differences = [(As[j]-As[3*(j//3)+i])*x-(bs[j]-bs[3*(j//3)+i]) for j in other]
    Di = s.Matrix.hstack(*(d/2 for d in differences))
    Ci = B0*x-c0+sum((d/2 for d in differences),s.zeros(3,1))
    qi = s.Matrix([1-2*p[j] for j in other])
    assert Ci == Cs[i] and Di*qi == Ci
    assert all(-1 <= z <= 1 for z in qi)
    box_witnesses.append({'i':i,'p':list(map(str,p)),'q':list(map(str,qi)),'C':list(map(str,Ci)),'rank_D':Di.rank()})

# Exact Farkas certificate: if p>=0 and A*p=f, 0<=y^T A p=y^T f=-79.
y = s.Matrix([-1664,-960,1920,1170,-1530,1785])
aty = A.T*y
assert list(aty) == [480,0,0,45,0,525,0,345,0]
assert all(z >= 0 for z in aty) and (f.T*y)[0] == -79
out['PH1_161'] = {
    'status':'new fully specified completion, not the omitted original transition/reward arrays',
    'beta':str(B),'gamma':str(gamma),'alpha':'alpha(s_prime|s,a)=1[s_prime=a]',
    'r':str(reward),'x':list(map(str,x)),'Q_at_x':str(Q),'rank_T':T.rank(),
    'box_witnesses':box_witnesses,'farkas_y':list(map(str,y)),
    'A_transpose_y':list(map(str,aty)),'f_transpose_y':str((f.T*y)[0]),
    'no_feasible_policy':True,
}
path = Path(__file__).with_name('verification_141_161.json')
path.write_text(json.dumps(out,ensure_ascii=False,indent=2))
print(json.dumps(out,ensure_ascii=False,indent=2))
