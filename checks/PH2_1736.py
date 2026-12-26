import sympy as S

R = S.Rational
O = S.Matrix([[5,3],[7,1],[3,5],[1,7]])/16
Ta = S.Matrix([[5,3],[3,5]])/8
Tb = S.Matrix([[3,5],[5,3]])/8
Ts = [Ta,Tb]
policies = [[0,0,0,0],[0,0,1,1]]
assert O.rank() == 2 and all(T.det() != 0 for T in Ts)
assert all(x > 0 for T in Ts for x in T) and all(x > 0 for x in O)
assert all(sum(O[:,s]) == 1 for s in range(2))
assert all(sum(T[s,:]) == 1 for T in Ts for s in range(2))
# Every predictive belief lies in [3/8, 5/8] after a transition;
# the observation threshold policy agrees throughout that interval.
for p in [R(3,8), R(5,8), R(1,2)]:
    posterior = [p*O[i,0]/(p*O[i,0]+(1-p)*O[i,1]) for i in range(4)]
    assert all(posterior[i] >= R(1,2) for i in (0,1))
    assert all(posterior[i] <= R(1,2) for i in (2,3))
    if p == R(1,2):
        assert all(posterior[i] > R(1,2) for i in (0,1))
print('determinants:', Ta.det(), Tb.det())
results = []
for policy in policies:
    P = S.zeros(2,2)
    for u in range(2):
        for i in range(4):
            for s in range(2):
                P[u,s] += O[i,u]*Ts[policy[i]][u,s]
    d0 = S.factor(P[1,0]/(P[0,1]+P[1,0]))
    d = [d0,1-d0]
    assert all(x > 0 for x in d)
    print('stationary:', *d)
    # joint of previous observation, current state, current observation and next observation, conditional on a
    J = [[[[S.S.Zero for k in range(4)] for j in range(4)] for s in range(2)] for i in range(4)]
    for i in range(4):
        for s in range(2):
            for j in range(4):
                if policy[j] != 0: continue
                for k in range(4):
                    J[i][s][j][k] = sum(d[u]*O[i,u]*Ts[policy[i]][u,s] for u in range(2))*O[j,s]*sum(Ta[s,v]*O[k,v] for v in range(2))
    prob = sum(J[i][s][j][k] for i in range(4) for s in range(2) for j in range(4) for k in range(4))
    J = [[[[x/prob for x in row] for row in state] for state in obs] for obs in J]
    w = [sum(J[i][s][j][k] for i in range(4) for j in range(4) for k in range(4)) for s in range(2)]
    assert all(x > 0 for x in w)
    V1 = S.Matrix(4,2,lambda i,s: sum(J[i][s][j][k] for j in range(4) for k in range(4))/w[s])
    V2 = S.Matrix(4,2,lambda j,s: sum(J[i][s][j][k] for i in range(4) for k in range(4))/w[s])
    V3 = S.Matrix(4,2,lambda k,s: sum(J[i][s][j][k] for i in range(4) for j in range(4))/w[s])
    assert all(V.rank() == 2 for V in [V1,V2,V3])
    assert V3 == O*Ta.T
    if policy == policies[1]:
        print('V2:', list(V2))
        assert V2 == S.Matrix([[R(5,12),R(3,4)],[R(7,12),R(1,4)],[0,0],[0,0]])
    K12 = S.Matrix(4,4,lambda i,j: sum(J[i][s][j][k] for s in range(2) for k in range(4)))
    K32 = S.Matrix(4,4,lambda k,j: sum(J[i][s][j][k] for s in range(2) for i in range(4)))
    K31 = S.Matrix(4,4,lambda k,i: sum(J[i][s][j][k] for s in range(2) for j in range(4)))
    results.append((w,V1,V2,V3,K12,K32,K31))
K12 = (results[0][4]+results[1][4])/2
K32 = (results[0][5]+results[1][5])/2
K31 = (results[0][6]+results[1][6])/2
A = K32*K12.pinv()
B = K31*K12.T.pinv()
M = A*K12*B.T
w = [(results[0][0][s]+results[1][0][s])/2 for s in range(2)]
V3 = results[0][3]
claimed = V3*S.diag(*w)*V3.T
actual, rhs = M[0,0], claimed[0,0]
print('M2[1,1]:', actual, '=', S.Rational(2671043,41082880))
print('claimed:', rhs, '= 2672110/41082880')
print('difference:', actual-rhs)
assert actual == R(2671043,41082880) and rhs == R(4529,69632) and actual-rhs == R(-1067,41082880)
print('OK')
