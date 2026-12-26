from sympy import Matrix, Rational as R, eye, zeros, linsolve, symbols

B = Matrix([[1,1,2],[2,1,1],[1,2,1]])/4
r = Matrix([[2,R(17,16),R(7,4)],[R(3,16),2,R(31,16)],[2,2,R(11,4)]])
x = Matrix([R(7,2),R(7,2),4]); gamma = R(1,2)
p = [Matrix(3,3,[-R(76,435),R(76,435),1,R(47,435),R(388,435),0,1,0,0]),
     Matrix(3,3,[R(164,1305),R(1141,1305),0,0,1,0,R(527,1305),-R(527,1305),1]),
     Matrix(3,3,[R(29,144),R(1,15),R(527,720),R(527,1440),1,-R(527,1440),0,0,1])]
assert all(sum(B[s,o] for o in range(3)) == 1 and all(B[s,o]>=0 for o in range(3)) for s in range(3))
assert 0 < gamma < 1
# alpha(s'|s,a) = 1 if s'=a, otherwise 0
alpha = [[[int(t == a) for t in range(3)] for a in range(3)] for s in range(3)]
assert all(sum(alpha[s][a]) == 1 and min(alpha[s][a]) >= 0 for s in range(3) for a in range(3))
# L(p) = (I,0) + T p, with columns from (5)-(6).
T = Matrix.hstack(*[Matrix([ -gamma*B[s,o]*alpha[s][a][t] for s in range(3) for t in range(3)] + [B[s,o]*r[s,a] for s in range(3)]) for o in range(3) for a in range(3)])
assert T.rank() == 9
Q = Matrix(3,3,lambda s,a: r[s,a] + gamma*sum(alpha[s][a][t]*x[t] for t in range(3)))
F = Matrix(3,9,lambda s,k:B[s,k//3]*Q[s,k%3])
N = Matrix(3,9,lambda o,k:int(k//3==o))
H = F.col_join(N); h = x.col_join(Matrix([1,1,1]))
Cs=[]
for i in range(3):
    assert all(sum(p[i][o,a] for a in range(3)) == 1 for o in range(3))
    assert all(0 <= p[i][o,a] <= 1 for o in range(3) for a in range(3) if a != i)
    assert F*Matrix(list(p[i])) == x
    base = Matrix(3,3,lambda o,a:int(a==i))
    cols=[]
    for o in range(3):
        for a in range(3):
            if a != i:
                d=zeros(3,3); d[o,a]=1; d[o,i]=-1
                cols.append(-F*Matrix(list(d))/2)
    D=Matrix.hstack(*cols)
    C=x-F*Matrix(list(base))+sum(cols,zeros(3,1))
    q=Matrix([1-2*p[i][o,a] for o in range(3) for a in range(3) if a != i])
    assert D*q == C and all(abs(z)<=1 for z in q)
    Cs.append(C)
    print('p',i, list(p[i]), 'C',list(C), 'q',list(q))
# A nonnegative linear combination of policy coordinates must equal -79.
target=Matrix([[480,0,0,45,0,525,0,345,0]])
sol=next(iter(linsolve((H.T,target.T))))
free=set().union(*(z.free_symbols for z in sol)); lam=Matrix([z.subs({t:0 for t in free}) for z in sol])
assert lam.T*H == target and (lam.T*h)[0] == -79
print('certificate multipliers',list(lam),'coefficients',list(target),'right side',(lam.T*h)[0])
print('beta',B,'reward',r,'x',list(x),'rank',T.rank())
print('OK')
