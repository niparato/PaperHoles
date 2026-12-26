from itertools import product
import sympy as s

q = s.symbols('x0 x1 z0 z1', real=True)
tau, C = s.symbols('tau C', positive=True)
actions = list(product(range(2), repeat=2))
Q = s.Matrix([16-q[i]*q[2+j]-q[2+j]**2 for i, j in actions])
y = dict(zip(actions, (14, 4, 13, 1)))
u, = [a for a in actions if y[a] == max(y.values())]
assert u == (0, 0)
r = Q - s.Matrix(list(y.values()))
assert all(f.is_polynomial(*q) for f in Q)
star = (1, 2, 1, 3)
fits = s.solve_poly_system(list(r), *q)
assert set(fits) == {star, tuple(-x for x in star)}
print('Equations (14), (17), (20), (21), (23):', Q.T, y, fits)

# Dividing both softmax weights by the weight of action 0 gives these odds.
odds = [s.exp((q[k+1]-q[k])/tau) for k in (0, 2)]
mu = s.Matrix([odds[0]**i * odds[1]**j / ((1+odds[0])*(1+odds[1]))
               for i, j in actions])
L = sum(w*d**2 for w, d in zip(mu, r))
H = s.hessian(L, q)
for p in fits:
    at = dict(zip(q, p))
    gaps = [p[k+1]-p[k] for k in (0, 2)]
    assert list(map(abs, gaps)) == [1, 2]
    g = tuple(1 if d > 0 else 0 for d in gaps)
    w = mu.subs(at)
    assert all(a.is_positive for a in w) and s.simplify(sum(w)-1) == 0
    assert s.limit(w[actions.index(g)], tau, 0, '+') == 1
    J = Q.jacobian(q).subs(at)
    assert J.det() == -12
    assert L.subs(at) == 0 and all(L.diff(x).subs(at) == 0 for x in q)
    h = H.subs(at)
    assert (h-2*J.T*s.diag(*w)*J).applyfunc(s.simplify).is_zero_matrix
    # Positive weights and invertible J imply positive definiteness.
    print(p, 'greedy', g, 'gaps', gaps, 'det J', J.det())
    if p != star:
        continue
    assert g == (1, 1) and y[u]-y[g] == 13
    rhs = -2*(y[u]-y[g])/tau
    assert s.limit(rhs, tau, 0, '+') == -s.oo
    print('(21)', rhs)
    for i, target in enumerate((18, 128)):
        e = s.eye(4)
        v = e[:, 2*i+u[i]] - e[:, 2*i+g[i]]
        curvature = (v.T*h*v)[0]
        actual = s.limit(curvature, tau, 0, '+')
        slope = (J*v)[actions.index(g)]
        assert actual == 2*slope**2 == target and actual > 0
        switched = list(g)
        switched[i] = u[i]
        gain = y[tuple(switched)]-y[g]
        assert gain == (3, 12)[i]
        print('v', v.T, 'slope', slope, 'limit', actual, 'gain', gain)
        for new in (g, tuple(switched)):
            approx = -C*(y[new]-y[g])/tau
            assert s.limit(approx, tau, 0, '+') < actual
            print('(23)', new, approx)
print('OK')
