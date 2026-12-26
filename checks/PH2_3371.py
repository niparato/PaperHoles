from sympy import Matrix, Rational as R, diag, eye, symbols, factor, simplify

print('Proposition 2.11 p. 4, p. 5; Assumption 2.2; Lemmas 2.8, 2.9 (10); Theorem 2.7; (13), (15); B.2 pp. 14-15; B.5 p. 16')
t, e = R(1, 100), R(1, 10000)
priors = (R(1, 10), R(9, 10))
costs = (5, R(5, 9))
weights = [1]
assert min(priors + costs) > 0 and sum(priors) == 1
assert min(weights) >= 0 and sum(weights) == 1
p, q = (x*y for x, y in zip(priors, costs))
assert p == q == R(1, 2)
print('t,e,priors,costs,p,q:', t, e, priors, costs, p, q)
mc, mk = Matrix([1, t]), Matrix([0, 0])
d = mc - mk
C, K = diag(e, 1-e*t**2), diag(1-e, e*t**2)
Q = diag(0, 1-t**2)
S = C + K
assert all(x.is_finite for M in (mc, mk, C, K, Q) for x in M)
assert S == eye(2) and Q.is_positive_semidefinite
assert K.is_positive_definite and C.is_positive_definite
assert C-Q == diag(e, (1-e)*t**2) and (C-Q).is_positive_definite
limit = 1/max(Q.eigenvals())  # S = I
assert 0 < 1 < limit == 1/(1-t**2)
print('beta_max:', limit)
beta, a = symbols('beta a', real=True)
w = (S-beta*Q).inv()*d
J = d.dot(w)
assert simplify(J - (1+t**2/(1-beta*(1-t**2)))) == 0
assert simplify(J.diff(beta) - t**2*(1-t**2)/(1-beta*(1-t**2))**2) == 0
assert t**2*(1-t**2) > 0 and 1-Q[1,1] > 0
A = w.dot((C-beta*Q)*w)
B = w.dot(K*w)
assert simplify(A+B-J) == 0
J0, A0, B0 = [x.subs(beta, 0) for x in (J, A, B)]
J1, A1, B1 = [x.subs(beta, 1) for x in (J, A, B)]
assert w.subs(beta, 0) == d and w.subs(beta, 1) == Matrix([1, 1/t])
assert J0 == R(10001, 10000) < J1 == 2 and A1 == B1 == 1
print('J, A, B:', J0, A0, B0, '->', J1, A1, B1)
assert A0/(A0+B0) < A1/(A1+B1) == R(1, 2)


def F(x, y, u, v):
    return p*x/(x+u**2) + q*y/(y+v**2)


a0 = R(1, 10)
b0 = J0-a0
x, y, v = R(1, 5000), 1, R(9, 10)
assert 0 < A0 <= x and 0 < B0 <= y and b0 >= v > 0 and a0 > 0
upper = F(x, y, a0, v)
assert F(A0, B0, a0, b0) <= upper == R(5281, 18462)
print('A,B upper bounds, a,b lower bound, G0 bound:', x, y, a0, v, upper)
b = J1-a
f = F(A1, B1, a, b)
G1 = f.subs(a, J1/2)
assert G1 == R(1, 2)
assert factor(2*(1+a**2)*(1+b**2)*(f-G1) - (1-(a*b)**2)) == 0
assert factor(1-a*b-(a-1)**2) == 0  # ab >= 0 on the threshold interval
increase = weights[0]*(G1-upper)
assert weights[0]*(J1-J0) > 0 and increase == R(1975, 9231) > 0
print('G1, minimum guaranteed increase:', G1, increase)

# s/(s+r^2) increases with the variance s and decreases with the distance r.
# The repair uses only this: with w fixed, a mean step (i) changes only the gap, a covariance step (ii) only A.
s, r = symbols('s r', positive=True)
assert simplify((s/(s+r**2)).diff(s) - r**2/(s+r**2)**2) == 0
assert simplify((s/(s+r**2)).diff(r) + 2*s*r/(s+r**2)**2) == 0

# On the path above, A falls for every fixed direction z, while the gap z.d and B do not depend on beta.
z = Matrix(symbols('z1 z2', real=True))
Az = z.dot((C-beta*Q)*z)
assert simplify(Az.diff(beta) + (1-t**2)*z[1]**2) == 0
start, end = [Az.subs({z[0]: d[0], z[1]: d[1], beta: i}) for i in (0, 1)]
assert start == A0 > end > 0
print('A at the initial w kept fixed:', start, '->', end)

# One dimension, w = 1: mu_k = 0, Sigma_k = 1, mu_c = 10-8*tau, Sigma_c = (9-8*tau)^2.
tau = symbols('tau', real=True)
gap, var = 10-8*tau, (9-8*tau)**2
Jt = gap**2/(var+1)
assert simplify(Jt.diff(tau) - 256*(1-tau)*(5-4*tau)/(var+1)**2) == 0  # > 0 for 0 <= tau < 1
(g0, v0, j0), (g1, v1, j1) = [[h.subs(tau, i) for h in (gap, var, Jt)] for i in (0, 1)]
bound = F(v0, 1, 7, 3)
assert g0 == 7+3 and j0 == R(50, 41) and bound == R(47, 130) < G1
assert (g1, v1, j1) == (J1, A1, 2)  # same gap and variances as at beta = 1, so G = G1
print('one dimension: gap', g0, '->', g1, '; J', j0, '->', j1, '; G at most', bound, '->', G1)
print('OK')
