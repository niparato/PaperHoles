from itertools import product

from sympy import (Function, Matrix, Rational, cos, diff, expand, eye, integrate,
                   pi, simplify, sin, sqrt, symbols)

x = Matrix(symbols('x1:4', real=True))
r = sqrt(x.dot(x))
f = x[0]*x/r**5
S = x*f.T
R = Rational(3, 2)
assert 0 < 1 < R < 2 and S == S.T
t = symbols('t', positive=True)
assert simplify(f.subs(dict(zip(x, t*x))) - t**(-3)*f).is_zero_matrix
for j in range(3):
    assert simplify(sum(diff(S[i,j], x[i]) for i in range(3))) == 0

# Polar axis x1. The angular Jacobian gives the outward area vector.
u, v = symbols('u v', real=True)
w = Matrix([cos(u), sin(u)*cos(v), sin(u)*sin(v)])
p = R*w
da = simplify(p.diff(u).cross(p.diff(v)))
assert simplify(da - R**2*sin(u)*w).is_zero_matrix

def sphere(expr):
    return integrate(simplify(expr), (v, 0, 2*pi), (u, 0, pi))

area = sphere(w.dot(da))
normal = simplify(S[:,0].subs(dict(zip(x, p))).dot(da))
assert simplify(normal - w[0]**2*sin(u)) == 0
flux = sphere(normal)
assert area == 4*pi*R**2 and flux == 4*pi/3

# Arbitrary value and first derivatives of A at a point, represented by
# an affine field. Only these derivatives enter the curl identity.
J = Matrix(3, 3, symbols('j0:9'))
a, b, c = A = Matrix(symbols('a b c')) + J*x
B = Matrix([[0,c,-b],[-c,0,a],[b,-a,0]])
assert B == -B.T
column = Matrix([sum(diff(B[i,k], x[k]) for k in range(3)) for i in range(3)])
curl = Matrix([diff(c,x[1])-diff(b,x[2]), diff(a,x[2])-diff(c,x[0]),
               diff(b,x[0])-diff(a,x[1])])
assert column == curl
# Check closed-surface cancellation for the linearization. The general
# argument uses Stokes or nested patches, not an affine restriction on K.
zero_flux = sphere(column.dot(da))
assert zero_flux == 0 and flux != zero_flux
bound = (flux-zero_flux)/area
epsilon = Rational(4, 27)
assert bound >= epsilon > 0

# Repair: the potential on [0,T] x D, written for three space dimensions.
# G_ij is the integral of (t-s) S_ij(s,x) over 0 <= s <= t, so G = G_t = 0 at t = 0.
time = symbols('time', real=True)
y = [time, *x]
G = Matrix(3, 3, lambda i, j: Function(f'G{min(i,j)}{max(i,j)}')(*y))
W = [Function(f'w{i}')(*x) for i in range(3)]
phi = Function('phi')(*x)
D = Matrix(3, 3, lambda i, j: diff(W[j], x[i]))
P = G + time*(D + D.T - D.trace()*eye(3)) + phi*eye(3)

def K(i, k, j, l):
    """K_{ikjl}: K_{i0j0} = P_ij and the components forced by the symmetries."""
    if (i == 0) == (k == 0) or (j == 0) == (l == 0):
        return 0
    return (-1)**((i == 0) + (j == 0))*P[max(i, k)-1, max(j, l)-1]

for i, k, j, l in product(range(4), repeat=4):
    assert K(i,k,j,l) == -K(k,i,j,l) == -K(i,k,l,j) == K(j,l,i,k)
Phi = Matrix(4, 4, lambda i, j: sum(diff(K(i,k,j,l), y[k], y[l])
                                    for k in range(4) for l in range(4)))
laplace = lambda g: sum(diff(g, z, 2) for z in x)
S_tt = diff(G, time, 2)  # the given S_ij
for i in range(3):
    assert all(expand(Phi[i+1,j+1] - S_tt[i,j]) == 0 for j in range(3))
    # Phi_0i starts from -Laplace w_i = S_0i and has t-derivative -sum_j d_j S_ij.
    rest = -sum(diff(G[i,j], time, x[j]) for j in range(3))
    assert expand(Phi[0,i+1] + laplace(W[i]) - rest) == 0
# Phi_00 starts from Laplace phi = S_00 and has t-derivative -sum_i d_i Phi_0i.
rest = sum(diff(G[i,j], x[i], x[j]) for i in range(3) for j in range(3))
rest += time*sum(diff(laplace(W[i]), x[i]) for i in range(3))
assert expand(Phi[0,0] - laplace(phi) - rest) == 0
assert expand(diff(Phi[0,0], time) + sum(diff(Phi[0,i+1], x[i]) for i in range(3))) == 0

print('Theorem 2.4 (10); Definition 2.2 (9); Appendix A.3 p. 15 (34)')
print('A = (B_23, B_31, B_12); curl =', curl.T)
print('R =', R, 'area =', area, 'fluxes =', flux, zero_flux)
print('uniform error >=', bound, 'epsilon =', epsilon)
print('repair: Phi(K) = S on [0,T] x D, checked symbolically')
print('OK')
