from sympy import (Symbol, diag, exp, eye, integrate, log, oo, pi, simplify,
                   solve, summation, symbols, zeros)

print('Theorem 2 (p. 4), Assumption B.1 (p. 19), (99)-(100) (p. 23), (10), (189)')
n = Symbol('n', integer=True, positive=True)
t, r = symbols('t r', positive=True)
a, sigma = -1, 1
q = 2**(-n)
assert q.is_positive and summation(q, (n, 1, oo)) == 1
s = exp(a*r)
assert s.subs(r, 0) == 1 and s.diff(r) == a*s and s.limit(r, oo) == 0
assert sigma > 0
# (4) and (5), per coordinate
vt = integrate(s**2*sigma**2*q, (r, 0, t))
vi = -sigma**2*q/(2*a)
assert integrate(s**2*sigma**2*q, (r, 0, oo)) == vi == q/2
c = simplify(vt/vi)
assert simplify(c - (1-exp(-2*t))) == 0
assert c.subs(t, 0) == 0 and simplify(c.diff(t)).is_positive
assert simplify(1-c).is_positive
print('Q_inf/Q =', simplify(vi/q), 'Q_t/Q_inf =', c)
# Expected summands; each is the indicated scale times a standard normal square.
w = 2**(n+1)
li, lt = simplify(w*vi), simplify(w*vt)
assert li == 1 and simplify(lt-c) == 0
# Strong law: probability of limit 1 for each of the two scales.
p_inf, p_t = [int(simplify(1-scale).is_zero) for scale in (li, lt)]
assert p_inf == 1 and p_t == 0 and 1-p_t > 1-p_inf
print('Event probabilities:', p_inf, p_t)
U = 1
Z = exp(-U)
assert Z.is_positive and exp(-U)/Z*p_inf > p_t
print('Z =', Z)
for N in (1, 2, 8):
    I = eye(N)
    A = a*I
    Q = diag(*(q.subs(n, k) for k in range(1, N+1)))
    assert A == A.T and A == -I and A*Q == Q*A
    assert Q == Q.T and Q.is_positive_definite and Q.trace() < 1
    assert (t*A).exp()*zeros(N, 1) == zeros(N, 1)
    V = -sigma**2*A.inv()*Q/2
    Vt = diag(*(vt.subs(n, k) for k in range(1, N+1)))
    theta = I-(2*t*A).exp()
    assert (Vt-V*theta).applyfunc(simplify) == zeros(N)
    D = theta-I
    hs2 = (D.T*D).trace()
    assert hs2 == N*exp(-4*t) and hs2.is_positive
    print('N =', N, 'squared Hilbert-Schmidt norm =', hs2)
# Repair: e^{tA}(H) in Q^{1/2}(H) means exp(-2*t*l) <= K_t*q in every mode (A -> -l).
ratio = (exp(-2*t)/q).limit(n, oo)
assert ratio == oo
print('A = -I: sup of exp(-2*t)/q =', ratio, '(condition fails)')
l, p, b, T, v, th = symbols('l p b T v th', positive=True)
g = p*log(l)-2*t*l  # log of l**p*exp(-2*t*l); Laplacian with Q = (-A)**(-p)
assert solve(g.diff(l), l) == [p/(2*t)] and g.diff(l, 2).is_negative
print('Laplacian: K_t =', simplify((l**p*exp(-2*t*l)).subs(l, p/(2*t))))
# Cameron-Martin norm of the mean: l*exp(-2*t*l)/q <= K_{t/2}*l*exp(-t*l).
h = log(l)-t*l
assert solve(h.diff(l), l) == [1/t] and h.diff(l, 2).is_negative
print('l*exp(-t*l) <=', simplify((l*exp(-t*l)).subs(l, 1/t)))
# One mode of (9): N(m, th*v) against N(0, v), with 1-th in place of exp(2tA).
x, m = symbols('x m', real=True)
exact = -log(th)/2-(x-m)**2/(2*th*v)+x**2/(2*v)
nine = -log(th)/2-m**2/(2*th*v)+m*x/(th*v)-(1-th)*x**2/(2*th*v)
assert simplify(exact-nine) == 0
# Schedule (189): sigma_s**2 = sigma_T**2*exp(2*b*(T-s)) for s < T, sigma_inf = sigma_T.
rho = l*(1-exp(-2*T*(l-b)))/(l-b)  # Q_T/Q_inf in a mode
assert rho.subs(T, 0) == 0 and simplify(rho.diff(T)-2*l*exp(2*b*T-2*l*T)) == 0
order = (l*(rho-1)).limit(l, oo)
assert order == b  # the eigenvalues of Theta_T-I are of order 1/l
L = symbols('L', positive=True)
total = simplify(summation((L/(pi*n))**2, (n, 1, oo)))  # Dirichlet modes l = (pi*n/L)**2 on (0, L)
assert simplify(total-L**2/6) == 0
print('(189): l*(Q_T/Q_inf-1) ->', order, '; sum of 1/l on (0, L) =', total)
print('OK')
