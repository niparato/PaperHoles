from fractions import Fraction as F
from sympy import Matrix, eye, sqrt, simplify

K, r, m, n = 2, 1, 100, 100
e1 = Matrix([1] + [0]*(m-1))
e2 = Matrix([0, 1] + [0]*(m-2))
u1, u2 = e1, e1/2 + sqrt(3)*e2/2
v = e1.T
s1 = s2 = 2
R, S = F(1, 2), F(1)
H, N = R, S
rmin = rmax = R
smin = smax = S
assert K == len([u1, u2]) and r == 1 and r < min(m, n)
assert u1.dot(u1) == u2.dot(u2) == 1 and (v*v.T)[0] == 1
assert R > 0 and S > 0
assert (u2.T*u1)[0] == R and (v*v.T)[0] == S
assert R <= H and S <= N and rmin <= R <= rmax and smin <= S <= smax
corrected = F(s2)/(R*S)
assert corrected*R*S == s2
avg = (s1*u1*v + s2*u2*v)/K
pivot = u1*((s1+corrected)/K)*v
assert avg.rank() == r
lhs = simplify(sum(x*x for x in pivot-avg))
def equation12(r, H, N, rmin, rmax, smin, smax):
    return (K-1)*(2*r*(1-H-N)+(1+(rmax/rmin)**2)*H**2+(1+(smax/smin)**2)*N**2)

rhs = equation12(r, H, N, rmin, rmax, smin, smax)
proof_left = sqrt(lhs)
proof_right = simplify(sum(x*x for x in u1-R*u2) + sum(x*x for x in v-S*v) + (corrected-F(s2)/(R*S))**2)
assert lhs == 3 and rhs == F(3,2) and lhs > rhs
assert proof_left == sqrt(3) and proof_right == F(3,4) and proof_left != proof_right
print('m = n = 100; K = 2; r = 1')
print('R_2 = H = 1/2; S_2 = N = 1; corrected Sigma_2 = 4')
print('equation (12): 3 > 3/2; gap = 3/2')
print('equation (31) (p. 27), decomposition of the error in (10): sqrt(3) != 3/4')

def repaired_bound(r, sigma, rho, tau):
    return simplify(sigma*sqrt(r)*(1/(rho*tau)-1+sqrt(2*(1-rho))+sqrt(2*(1-tau))))

bound = repaired_bound(r, s2, rmin, smin)
assert proof_left <= bound
print(f'repaired bound on the norm, r = {r}: {proof_left} <= {bound}')

r = 3
U = eye(m)[:, :r]
V = U.T
Sigma = R = S = eye(r)
assert r < min(m, n) and U.T*U == V*V.T == eye(r)
assert U*R == U and S*V == V
H, N = R.norm(), S.norm()
assert H == N == sqrt(3)
for A in (R, S):
    assert A.is_positive_definite and A.eigenvals() == {1: r}
corrected = R.inv()*Sigma*S.inv()
assert corrected.is_diagonal() and R*corrected*S == Sigma
avg = (U*Sigma*V + U*Sigma*V)/K
pivot = U*(Sigma+corrected)*V/K
assert avg == pivot == U*U.T and avg.rank() == r
lhs = (pivot-avg).norm()**2
rhs = equation12(r, H, N, F(1), F(1), F(1), F(1))
assert lhs == 0 and rhs == 18-12*sqrt(3) and rhs < lhs
print(f'r = {r}; equation (12): {lhs} > {rhs}')
bound = repaired_bound(r, 1, F(1), F(1))
assert sqrt(lhs) <= bound
print(f'repaired bound on the norm, r = {r}: {sqrt(lhs)} <= {bound}')
print('OK')
