import math
import sympy as s

# Independent normal coordinates are Z, G, N1, N2, N1', N2', M1, M2.
d = s.Rational(1, 4)
a = s.sqrt(1-d*d)
basis = s.eye(8)
z, g, n1, n2, n1p, n2p, m1, m2 = [basis.row(i) for i in range(8)]
x1, x2 = a*z+d*n1, a*g+d*n2
u1, u2 = a*x1+d*n1p, a*x2+d*n2p
zh, gh = (u1+u2)/s.sqrt(2), u2

def cov(*rows):
    A = s.Matrix.vstack(*rows)
    return s.simplify(A*A.T)

def cond_cov(A, B):
    return s.simplify(cov(*A)-s.Matrix.vstack(*A)*s.Matrix.vstack(*B).T * cov(*B).inv() * s.Matrix.vstack(*B)*s.Matrix.vstack(*A).T)

def mi_gaussian(A, B):
    return s.simplify(s.log(cov(*A).det()*cov(*B).det()/cov(*(A+B)).det())/2)

assert cov(x1,x2) == s.eye(2) and cov(u1,u2) == s.eye(2)
assert s.simplify(s.Matrix.vstack(zh, gh)[:, :].rank()) == 2
assert mi_gaussian([z], [x1,x2]) == s.log(4)
assert mi_gaussian([zh], [x1,x2]) == s.log(4)
assert mi_gaussian([zh], [gh]) == s.log(2)/2
assert mi_gaussian([z,g], [x1,x2]) == mi_gaussian([zh,gh], [x1,x2])
C = cond_cov([zh,gh], [x1,x2])
assert s.simplify(C[0,0]*C[1,1]/C.det()) == 2
assert cond_cov([z,g],[x1,x2])[0,1] == 0
# The score target is -N_t/sigma(t). Check its Gaussian conditional
# expectation at t=1 against the proposed score, using q=e^{-1}.
q = s.exp(-1)
xt1, xt2 = q*a*u1+s.sqrt(1-q*q)*m1, q*a*u2+s.sqrt(1-q*q)*m2
nt1 = (xt1-q*x1)/s.sqrt(1-q*q)
B = s.Matrix.vstack(xt1,u1,u2)
coeff = s.simplify((-nt1/s.sqrt(1-q*q))*B.T*cov(xt1,u1,u2).inv())
assert all(s.simplify(v.rewrite(s.exp)) == 0 for v in coeff-s.Matrix([[-1/(1-q*q), q*a/(1-q*q), 0]]))
assert mi_gaussian([gh], [x1,x2]) == mi_gaussian([g], [x1,x2])
print('rounded mutual information:', format(float(s.log(2)/2), '.6f'))
assert d < s.Rational(1,2) and d < 1/s.sqrt(2)
assert -math.log(math.sqrt(1-float(d))) < 1
# The bound is violated for every fixed C3 by sufficiently small delta.
for C3 in (1, 10, 100):
    delta = min(0.25, math.log(2)/(16*C3))
    assert math.log(2)/2 > 2*C3*delta
print('Theorem 4.1; Definition 3.1; Assumptions 3.5-3.6; Lemma B.2; Eq. 14; p. 28')
print('delta = 1/4; I(Z;X) = I(Zhat;X) = log 4 =', float(s.log(4)))
print('I(Zhat;Ghat) = I(Zhat;Ghat|X) = (1/2) log 2 =', float(s.log(2)/2))
print('I(Z;G|X) = 0; lambda_s = sigma_X^2 = 1; d_X = 2; bound = 2 C3 delta')
print('OK')
