from sympy import (Matrix, Rational as Q, eye, symbols, simplify, exp, log,
                   sqrt, integrate, pi, cos, sin, limit, oo, ceiling, E, summation)

x, y, r, t, s = symbols('x y r t s', real=True)
q = Matrix([x, y])
d = len(q)
M = eye(d)
assert M.is_positive_definite
R = 1
p = R * Matrix([cos(t), sin(t)])
assert simplify(p.dot(p)) == R**2
normal = p / R
curvature = simplify(normal.diff(t).norm() / p.diff(t).norm())
rho = Q(1, 2)
assert 0 < rho < 1 / curvature
phi = p + s * normal
assert simplify(phi.dot(phi) - (R+s)**2) == 0
assert simplify(phi.jacobian([s, t]).det()) == R+s and R-rho > 0
Ln = simplify(curvature / (1-curvature*rho))
U = q.dot(q)/2
grad = Matrix([U.diff(z) for z in q])
assert grad == q and grad.jacobian(q) == eye(d)
L = m = 1
G = simplify(grad.subs({x:p[0], y:p[1]}).norm())
assert G == R and m > 0
radial = integrate(r*exp(-r**2/2), (r, 0, R))
half = simplify(pi*radial/(2*pi*radial))
weights = Matrix([half, 1-half])
beta = 1/half
start = Matrix([beta*half, 0])
assert sum(start) == 1 and max(a/b for a,b in zip(start, weights)) == beta == 2
# The density ratio is constant on each half, so this TV is exact.
tv = sum(abs(v) for v in start-weights)/2
assert tv == Q(1, 2)
common = [1/(G*sqrt(d)), 1/(sqrt(L)*d), 1/(sqrt(L)*G), 1/(d*Ln), 1/(G**2*Ln)]
step43 = min(*common, rho/(sqrt(d)+G))
step45 = min(*common, 1/sqrt(m))
assert step43 > 0 and step45 == Q(1,4)
print('4.3, 4.5: step factors', step43, step45, 'Ln', Ln, 'TV', tv)

# Coefficients of pi_0 T^i in the difference of consecutive sums.
k, i = symbols('k i', integer=True, positive=True)
T = symbols('T')
A = (1 + summation(T**i, (i, 1, k-1)))/k
assert simplify(((k+1)*A.subs(k,k+1)-k*A*T).rewrite('Piecewise')) == 1
assert simplify(A.subs(T, 1)) == 1  # stationary term
eta, n = symbols('eta n', positive=True)
eps = exp(-n)
lower = (tv/eps-1)/2
assert simplify((2*lower+1)*eps-tv) == 0
exponent = 8*R*G+(8*L+2)*R**2
b43 = (R*exp(exponent)/eta**2+1)*log(beta/(16*eps))*n
b45 = log(log(beta/eps)+1)*n/(m*eta**2)
for bound in [b43, b45]:
    assert limit(bound/lower, n, oo) == 0
    print('threshold', bound, 'is little-o of', lower)
print('Lemma B.2 p. 17, (13); applications pp. 19, 21')
# A full refresh draws from pi irrespective of the current half.
P = weights * Matrix([[1, 1]])
assert P*weights == weights and P*P == P
block = 6
accuracy = Q(1,128)
assert 0 < accuracy < Q(1,2) and Q(1,block) < 1/(2*E)
length = int(ceiling(block*log(1/accuracy)))
assert length >= block*log(1/accuracy)
avg = sum((P**j for j in range(length)), Matrix.zeros(d))/length
error = sum(abs(v) for v in avg*start-weights)/2
assert error == tv/length and error > accuracy
print('block', block, 'uniform bound', Q(1,block), 'k', length, 'TV', error, '>', accuracy)
# Repair: the average over n = 6 steps, iterated J = ceil(log(1/eps)) times.
J = int(ceiling(log(1/accuracy)))
short = sum((P**j for j in range(block)), Matrix.zeros(d))/block
iterated = sum(abs(v) for v in short**J*start-weights)/2
assert iterated == tv/block**J and iterated <= accuracy
print('repair, n as in (16):', 'n', block, 'J', J, 'steps at most', J*(block-1), 'TV', iterated, '<=', accuracy)
print('OK')
