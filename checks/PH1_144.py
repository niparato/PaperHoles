from fractions import Fraction as F

P = ((F(3,4), F(1,4)), (F(1,4), F(3,4)))
gamma, budget = F(1,2), F(2)
mu = (F(1,2), F(1,2))
r = ((F(2), F(8)), (F(4), F(3)))
true = ((F(1), F(4)), (F(1), F(3,4)))
c = ((F(1), F(3,2)), (F(1), F(1,4)))
assert all(sum(row) == 1 and all(v > 0 for v in row) for row in P)
assert sum(mu) == 1 and all(v >= 0 for v in mu)
assert tuple(sum(mu[i]*P[i][j] for i in range(2)) for j in range(2)) == mu
assert 0 <= gamma < 1 and budget > 0
assert all(0 <= v <= 10 for row in r for v in row)
assert all(0 <= v <= 4 for matrix in (true,c) for row in matrix for v in row)

def value_and_advantage(mat):
    a, b = 1-gamma*P[0][0], -gamma*P[0][1]
    d, e = -gamma*P[1][0], 1-gamma*P[1][1]
    det = a*e-b*d
    v = ((e*mat[0][0]-b*mat[1][0])/det,
         (a*mat[1][0]-d*mat[0][0])/det)
    adv = tuple(tuple(mat[i][j] + gamma*sum(P[i][k]*v[k] for k in range(2)) - v[i]
                      for j in range(2)) for i in range(2))
    return v, adv

def returns(mat, x, y):
    return sum(mu[i] * ((1-p)*mat[i][0]+p*mat[i][1])
               for i,p in enumerate((x,y))) / (1-gamma)

vr, ar = value_and_advantage(r)
vc, ac = value_and_advantage(c)
vt, at = value_and_advantage(true)
assert returns(r,0,0) == 6 and returns(c,0,0) == budget
assert ar == ((0,6),(0,-1)) and ac == ((0,F(1,2)),(0,F(-3,4)))
for i in range(2):
    assert ac[i][0] == 0
    assert (ac[i][1] > 0) if ar[i][1] > 0 else (ac[i][1] <= 0)
assert returns(c,1,1) == F(7,4) <= budget
assert returns(r,1,1) == 11 > returns(r,0,0)
assert returns(r,1,1)-returns(r,0,0) == 5
# Affine coefficients for every stationary policy; safety gives x <= y/12,
# which bounds the reward by 6-y/2 and proves expert optimality.
def coeffs(mat):
    z = returns(mat,0,0)
    return z, returns(mat,1,0)-z, returns(mat,0,1)-z
assert coeffs(true) == (2,3,F(-1,4))
assert coeffs(r) == (6,6,-1)
assert -coeffs(true)[2]/coeffs(true)[1] == F(1,12)
assert coeffs(r)[1]*F(1,12)+coeffs(r)[2] == F(-1,2)
# The two advantage inequalities require incompatible multiplier bounds.
lo = ar[0][1]/ac[0][1]
hi = ar[1][1]/ac[1][1]
assert lo == 12 and hi == F(4,3) and lo > hi
print('Lemma 4.4, Assumption 4.3, Appendix C.2 p. 16')
print('reward values:', *vr, 'candidate cost values:', *vc, 'true cost values:', *vt)
print('reward advantages:', ar, 'cost advantages:', ac)
print('expert reward and cost:', returns(r,0,0), returns(c,0,0))
print('deviation reward and cost:', returns(r,1,1), returns(c,1,1))
print('true cost coefficients:', *coeffs(true), 'reward coefficients:', *coeffs(r))
print('safety x <= y/12; reward <= 6-y/2; gap:', returns(r,1,1)-returns(r,0,0))
print('multiplier bounds:', lo, hi, '; bounds 10 and 4; budget', budget)
print('OK')
