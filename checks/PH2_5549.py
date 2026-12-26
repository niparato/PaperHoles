import sympy as S

print('Theorem 4.15, Remark 4.16; Assumptions 2.2, 4.10, 4.14; Proposition 4.4; F.5 p. 17')
M, I, R = S.Matrix, S.eye(2), S.Rational
m, g = S.symbols('m g', real=True)
# Rows map independent standard normals (A, epsilon, eta) to (X, Y).
B = M([[1, 0, 0], [m, m, 1], [1, 1, 0]])
assert B.det() != 0
G = B*B.T
assert G.extract([0, 2], [0, 2]) == M([[1, 1], [1, 2]])
tau = G[2, 2]
assert 1/(tau-1) == 1
Sigma = G[:2, :2]
shift = G[1, 0]/G[0, 0]
gamma2 = (shift.subs(m,g)-shift.subs(m,0))**2*G[0,0]
F = (B[1,1].subs(m,g)-B[1,1].subs(m,0))**2
assert gamma2 == F == g**2
lo, hi, cap = R(1,2), S.Integer(2), R(1,4)
# Gershgorin: diagonal range [1,1+2m^2], off-diagonal |m|.
assert Sigma == M([[1,m],[m,1+2*m**2]])
assert 1-cap >= lo and 1+2*cap**2+cap <= hi
b = G[:2,2]/tau
C = S.simplify(Sigma-tau*b*b.T)
assert b == M([1/tau,m]) and C == S.diag(1-1/tau,1)
print('gamma^2, F, kappa, conditional slope, covariance:', gamma2,F,hi/lo,b,C)

# Conditional KL averaged over the two orders, by the Gaussian chain rule.
c,s = S.symbols('c s', real=True)
v = M([c,s])
def circle(x):
    return S.rem(S.expand(x), c**2+s**2-1, c)
D = circle((v.T*Sigma*v)[0]).subs(m,g)
h = circle((v.T*C*v)[0])
assert circle(h-(1-c**2/2)) == 0
assert D.subs(g,0) == 1 and circle(D-(c+g*s)**2-(1+g**2)*s**2)==0
delta = (v.T*b)[0].diff(m)*g
joint = tau*delta**2/(2*h)
marginal = (D+1/D-2)/4
bracket = c**2/(2*h)+(1+g**2)*s**2/D
assert circle(S.together(joint-marginal-gamma2*s**2*bracket).as_numer_denom()[0]) == 0
diff = v*v.T-S.diag(1,0)
assert circle(S.trace(diff**2)-2*s**2)==0
assert circle(S.trace(C*diff)-S.trace(diff**2)/4)==0
# h <= 1, D <= hi; max KL <= twice average <= twice joint.
cid = min(R(1,2),1/hi)/2
Cid = 2*(tau/(2*lo))*cap**2/2
assert cid == R(1,4) and Cid <= 2 and cid > 0
print('h, D, gap / squared distance bounds:',h,D,cid*gamma2,Cid)

J = M([[0,-1],[1,0]])
dC = J*C-C*J
cov_info = S.trace((C.inv()*dC)**2)/2
info = S.expand(cov_info+tau*((J*b).T*C.inv()*(J*b))[0])
assert cov_info == R(1,2) and info == 1+4*m**2
assert info.subs(m,cap) == R(5,4)
Rot = M([[c,-s],[s,c]])
assert circle(Rot.det()-1)==0
kl = circle((S.trace(Rot*C.inv()*Rot.T*C)-2)/2)
assert kl == s**2/4
ratio = S.cancel(kl/(gamma2*s**2))
a = S.symbols('alpha')
local = S.limit(kl.subs(s,S.sin(a))/(gamma2*a**2),a,0)
assert local == ratio and S.limit(local,g,0,dir='+') == S.oo
print('Fisher, maximum, covariance KL, ratio to g^2 sin^2:',info,info.subs(m,cap),kl,ratio)

moment = S.trace(C)**2+S.trace(C*C)
gap = C[1,1]-C[0,0]
risk = moment*(2/gap)**2
assert moment == R(7,2) and risk == 56
# floor(x) = x - f, 0 <= f < 1. Both choices of g obey the threshold.
C0, sub, n = S.symbols('C0 c_sub n', positive=True)
f = S.symbols('f')
N = 2 + 2*risk/sub - f
slack = S.simplify((N-1)*sub/2-risk)
assert slack == sub*(1-f)/2
# f < 1; even the limiting f = 1 leaves strict slack against c_sub.
assert S.simplify(((N-1)*sub-risk).subs(f,1)).is_positive
limit2 = C0/(8*n)
critical = C0/(2*gamma2)
assert S.simplify(critical.subs(g**2,limit2)/2-n).is_positive
print('moment, risk numerator, n, g, n*:',moment,risk,2+S.floor(2*risk/sub),S.Min(cap,S.sqrt(limit2)),critical)
print('uniform risk <=', risk/(n-1), '< c_sub/2; scaled slack:',slack)
print('OK')
