from fractions import Fraction as Q
from math import factorial

M = N = K = gamma = 1
L, Lf, G, delta = 128, 16, 20, Q(1, 256)
eta = beta = Q(1, 2**13)
T = 2**48
alpha = Q(1, 8*T)
print('Theorem 3.5, (14); Assumptions 3.2, 3.3, 3.4')
print('M N K gamma', M, N, K, gamma, 'L Lf G delta', L, Lf, G, delta)
print('eta = beta = 2^-13 =', eta, 'T = 2^48 =', T, 'alpha', alpha)
assert 1 <= N <= M and K > 0 and eta > 0
assert 0 < alpha < 1 and 6*N*N*T*T*alpha**2 <= 1
# 32 dominates even sqrt(135) + 5 sqrt(5).
assert 135 < 12**2 and 5 < 3**2 and 12+5*3 < 32
assert 0 < beta <= Q(N, 32*M*L)
assert gamma >= 32*M*L*delta/(2*N*Lf) and gamma == delta/(2*beta*Lf)
print('sufficient factor 32; terms 135, 5')

# Coefficients of sin and cos in the two negative log probabilities.
loss = [(1, -1), (1, 1)]
mean = tuple(Q(sum(col), len(loss)) for col in zip(*loss))
assert mean == (1, 0)
base = 3
s = Q(3, 2)  # strict upper bound on each harmonic amplitude, also after differentiation
assert all(a*a+b*b < s*s for a,b in loss)
# e < 3 by the factorial series; exp(3/2) > 4 by truncation.
assert base+s < 5 and delta < Q(1, 3**5)
assert sum((base-s)**i/factorial(i) for i in range(4)) > 4
p = Q(1, 4)
assert 1-2*p >= Q(1, 2) > delta
# Third output is the complement. Its log slope is bounded by
# (f1+f2)*s/f3. Bound the vector second derivative by the l1 norm.
assert 2*p*s/(1-2*p) <= s
assert 4*p*(s*s+s) < Lf
assert sum(a*a for a in mean) <= L**2
assert (1+gamma)*s <= G
# The KL derivative is a probability-weighted mean of negative log slopes.
assert all((a, -b) in loss for a,b in loss)
assert beta == eta  # u+ = (1-eta/beta)u + eta/beta*g
move = 2*G*eta
print('movement <=', 2*G, 'eta =', move)
assert (Q(1, 2)+move)**2 < Q(3, 4)
# For eta/2 <= |d| <= eta: cos(2d)>0 and sin(|d|)>=|d|/2 by Taylor bounds.
assert 1-2*eta**2 > 0 and 1-eta**2/6 >= Q(1, 2)
floor = (eta/2/2)**2
assert floor < Q(1, 4) < mean[0]**2
print('floor = eta^2 /', eta**2/floor, '= 2^-30 =', floor)

# (45),(47): eliminate Y using Y/X.
z = beta**2*L**2
ratio = 10*z/(1-Q(2*M-2*N, 2*M-N))
coef = Q(2*N, 2*M-N)+Q(2*M, N)
X = (Q(L, 2)+beta*L**2)/(1-5*z-coef*ratio)
Y = ratio*X
assert X > 0 and Y > 0
assert X*(1-5*z) == Q(L, 2)+beta*L**2+coef*Y
assert Y == 10*X*z+Y*Q(2*M-2*N, 2*M-N)
kappa = beta/2-5*X*beta**2
assert kappa > beta/4
print('(45),(47),(52) pp. 22-23: denominator coefficient', 5+coef*ratio/z, 'X', X, 'Y', Y, 'kappa', kappa)
x = u = teacher = 0
# At zero the KL derivative vanishes since sum f_i' = 0.
assert teacher == x
outputs = [x-eta*(a-u) for a,b in loss]
y = outputs[0]
assert all(v == y for v in outputs)
# (26)-(29): cos(y) + offset, with empty trajectory.
offset = -u+(y-x)/beta
assert 0 < abs(y) < 1 and offset == -1
assert -y*y/2+y**4/24 < 0
print('(26),(28),(29) p. 18: y', y, 'residual cos(eta) +', offset, '< 0')
optimum = base-mean[0]
local = [y]
assert len(local) == M == N
average = sum(local)/N
phi = sum((v-average)**2 for v in local)/M
assert phi == 0
# sin(y)<0 for -1<y<0, hence the initial gap is below the gap at zero.
gap_bound = base-optimum
rhs = (gap_bound+20*M*z*phi/N+18*beta*G/N)/(kappa*T)
assert 0 < rhs < Q(662, 10**13) and floor > 14*rhs
print('optimum', optimum, 'gap bound', gap_bound, 'Phi', phi)
print('RHS upper bound', rhs, '< 6.62 x 10^-11; ratio >', floor//rhs)
print('OK')
