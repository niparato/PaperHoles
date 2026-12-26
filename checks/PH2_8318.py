from sympy import Matrix, Rational, cos, eye, exp, integrate, log, ones, pi, simplify, sin, sqrt, symbols, zeros

I = eye(2)
R = Matrix([[0, -1], [1, 0]])
a = log(2)
A = -a*I + 2*pi*R
G = sqrt(2*a)*I
H = G*G.T
assert H.is_positive_definite and A != A.T
assert A*I + I*A.T + H == zeros(2)
x = Matrix(symbols('x y', real=True))
p = exp(-x.dot(x)/2)/(2*pi)
score = simplify(Matrix([p.diff(z)/p for z in x]))
assert p.is_positive and score == -x
current = simplify(A*x - H*score/2)  # J / p
assert current == 2*pi*R*x and current.jacobian(x).det().is_positive
print('H, score, J/p:', H, score, current)

s = symbols('s', real=True)
F = (s*A).exp()
B = F.subs(s, 1)
Q = simplify(F*H*F.T).applyfunc(lambda z: integrate(z, (s, 0, 1)))
assert B == I/2 and Q == 3*I/4
print('transition and innovation covariance:', B, Q)
# Map independent (X0, epsilon0, epsilon1) to the observations.
Z = zeros(2)
L = Matrix([[I, Z, Z], [B, I, Z], [B**2, B, I]])
C = L*Matrix.diag(I, Q, Q)*L.T
P = Matrix([[Z, Z, I], [Z, I, Z], [I, Z, Z]])
back = P*C*P.T
assert C.is_positive_definite and back == C
for i in range(3):
    for j in range(3):
        assert C[2*i:2*i+2, 2*j:2*j+2] == I/2**abs(i-j)
print('path covariance:', C)


def loss(cov):
    total = 0
    for i in range(2):
        start = eye(6)[2*i:2*i+2, :]
        delta = eye(6)[2*i+2:2*i+4, :] - start
        # Absolute increments are even, the Gaussian score is odd.
        assert score.subs({z: -z for z in x}) == -score
        V = delta*cov*delta.T
        assert V == I
        total += V.trace() + (H*start*cov*start.T*H.T).trace()
    return simplify(total/2)


forward, reverse = loss(C), loss(back)
assert forward == 2 + 8*a**2 and reverse - forward == 0
assert not forward < reverse
print('Eq. (10):', forward, reverse, 'gap:', reverse-forward)
# With equal priors, any decision region has the same probability in both laws.
r = symbols('r')
success = simplify((r + (1-r))/2)
assert 2*success == 1
print('success:', success)

# Any step size h: an adjacent pair (X, Y) has Cov(Y, X) = T = exp(h*A), the reversed pair has T.T.
h = symbols('h', positive=True)
T = exp(-a*h)*(cos(2*pi*h)*I + sin(2*pi*h)*R)
assert simplify(T.diff(h) - A*T) == zeros(2) and T.subs(h, 0) == I
E = Matrix([[0, 1], [1, 0]])  # exchange of the two coordinates
assert A.T == -a*I - 2*pi*R and E*A*E == A.T and E*H*E == H
assert simplify(E*T*E - T.T) == zeros(2)


def error(M, signed):
    """Eq. (9) at step h with the exact score, for Cov(second, first) = M."""
    cross = 2*(H*(M - I)).trace()/h if signed else 0  # vanishes for absolute increments
    return (2*I - M - M.T).trace()/h**2 + cross + (H*H.T).trace()


for signed in (False, True):
    assert simplify(error(T, signed) - error(T.T, signed)) == 0
assert simplify(error(T, False).subs(h, 1) - forward) == 0


def fitted_error(X, Y, step):
    """Mean of Eq. (17) with the estimates on p. 4; each row holds one observed pair."""
    n, D = X.rows, (Y - X)/step
    centred = X - ones(n, n)*X/n
    residual = D - X*(X.T*X).inv()*X.T*D  # Eq. (15)
    H_hat = step*residual.T*residual/n  # Eq. (16)
    misfit = D.applyfunc(abs) + centred*(centred.T*centred/(n - 1)).inv()*H_hat
    return (misfit.T*misfit).trace()/n


sample = Matrix([[1, 0], [0, 2], [-1, 1], [2, -1], [-3, 1]]), Matrix([[0, 1], [2, 1], [1, -2], [0, -1], [1, 1]])
assert fitted_error(sample[0]*E, sample[1]*E, h).equals(fitted_error(*sample, h))


def pair(M):
    return Matrix([[I, M.T], [M, I]])  # covariance of (X, Y)


# Mean log-likelihood of the true order minus that of the other order, a Kullback-Leibler divergence.
K_inv = pair(-T)/(1 - exp(-2*a*h))
assert simplify(pair(T)*K_inv - eye(4)) == zeros(4)
gain = simplify(((K_inv*pair(T.T)).trace() - 4)/2)
assert simplify(gain - 4*sin(2*pi*h)**2/(exp(2*a*h) - 1)) == 0
quarter = {h: Rational(1, 4)}
T4, gain4 = T.subs(quarter), simplify(gain.subs(quarter))
assert T4 == R/2**Rational(1, 4) and T4 != T4.T and simplify(gain4 - 4 - 4*sqrt(2)) == 0
print('step 1/4, Cov(Y, X):', T4)
print('step 1/4, both errors:', error(T, False).subs(quarter), error(T.T, False).subs(quarter))
print('log-likelihood gain at steps h, 1/4, 1:', gain, gain4, gain.subs(h, 1))
print('OK')
