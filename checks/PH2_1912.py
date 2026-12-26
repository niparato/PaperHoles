from fractions import Fraction as F

A, B, Q, R, g = F(3, 2), F(1), F(1), F(2), F(2, 7)
P, p = F(4), F(2)
M, w = 2, F(1)
s = [F(1, 2), F(3, 2)]
S = [F(1), F(1), F(12)]
a = [F(1, 4), F(3)]
assert B != 0 and Q > 0 and R > 0 and 0 < g < 1
assert all(z > 0 for z in S + a + [w]) and sum(s) >= M
# Bellman residual coefficients in x^2, xu, u^2, for both horizons.
for d, v, shift, coefficient in [(g, p, F(1, 3), F(18, 7)), (F(1), P, F(1), F(6))]:
    assert Q + d*v*A*A - v == coefficient*shift**2
    assert 2*d*v*A*B == 2*coefficient*shift
    assert R + d*v*B*B == coefficient
K = -g*p*A*B/(R+g*p*B*B)
Fcl = A+B*K
ratio = g*Fcl**2
assert K == -F(1, 3) and Fcl > 1 and ratio < 1
assert (Q+R*K*K)/(1-ratio) == p
assert (Q+R)/(1-(A-B)**2) == P
matrices = []
for i in range(M):
    t = s[i]/M
    left = t*A*A*S[0] - (S[0]-S[1] if i == 0 else S[2]) - w*Q
    off = t*A*B*S[0]
    bottom = t*B*B*S[0] - w*R
    det = left*bottom-off**2
    assert left < 0 and det > 0
    matrices.append((left, off, bottom, det))
assert all(a[i]*P == S[i+1] for i in range(M))
thresholds = [s[0]*w/(M*(w+a[0])), s[1]*w/(M*a[1])]
assert g > max(thresholds)
V = p + S[0]/w
change = V*(s[0]*Fcl**2+s[1]*Fcl**4)/M-V
assert change == F(1261, 576) and change > 0
# Equation (47), at x_k=1, with W(x)=x^2.
left47 = (s[0]*Fcl**2+s[1]*Fcl**4)/M-1
right47 = -S[1]-S[2]*Fcl**2+(s[0]*(Q+R*K*K)+s[1]*Fcl**2*(Q+R*K*K))/M
assert left47 > right47
for name, value in [('A',A),('gamma',g),('sigma',s),('S',S),('alpha',a),('matrices (top, off, bottom, determinant)',matrices),('thresholds',thresholds),('Bellman square coefficient',F(18,7)),('closed loop',Fcl),('discounted ratio',ratio),('decrease',change),('equation (47) left',left47),('equation (47) right',right47),('one-step threshold',w/(w+a[0]))]:
    print(name, value)
print('Theorem 4.4 p. 5; equations (10a), (10b), (10c), (12), (47) p. 16')
print('OK')
