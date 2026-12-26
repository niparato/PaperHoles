from itertools import combinations, permutations
from collections import Counter
from sympy import Matrix, Rational, eye, diag, zeros, symbols, tanh, atanh, simplify

V = range(4)
pairs = list(combinations(V, 2))
arrows = list(permutations(V, 2))
queries = [(i, j, C) for i, j in pairs for n in range(3)
           for C in combinations(sorted(set(V)-{i, j}), n)]


def separations(D, B):
    # A.5: store the arrowhead flags at the two ends of each traversal.
    adj = [[] for _ in V]
    reach = [{i} for i in V]
    for i, j in D:
        reach[i].add(j)
        adj[i].append((j, False, True))
        adj[j].append((i, True, False))
    for i, j in B:
        adj[i].append((j, True, True))
        adj[j].append((i, True, True))
    for k in V:
        for r in reach:
            if k in r:
                r.update(reach[k])

    def connected(i, j, C):
        # State: vertex, incoming head, incoming tail leaving the SCC.
        todo = [(v, head, not head and v not in reach[i]) for v, _, head in adj[i]]
        seen = set()
        while todo:
            state = todo.pop()
            if state in seen:
                continue
            seen.add(state)
            v, head, leaves = state
            if v == j:
                return True
            for w, here, there in adj[v]:
                if head and here:
                    if reach[v].isdisjoint(C):
                        continue
                elif v in C and (leaves or (not here and v not in reach[w])):
                    continue
                todo.append((w, there, not there and w not in reach[v]))
        return False

    return {q for q in queries if not connected(*q)}


t = Rational(1, 4)
G = Matrix([[0,0,0,0],[4,0,4,0],[5,0,0,0],[4,0,-1,0]]) / 17
H = Matrix([[0,0,1,1],[1,0,0,0],[0,1,0,0],[0,0,0,0]]) * t
D = diag(Rational(4624,3969), Rational(16,17), 1, Rational(16,17))


def edges(A):
    return {(i,j) for i,j in arrows if A[j,i]}


def precision(A, noise):
    assert noise.is_positive_definite and noise.is_diagonal()
    norm2 = sum(x*x for x in A)
    R = eye(4)-A
    assert norm2 < 1 and R.det() != 0 and A.diagonal().is_zero_matrix
    K = R.T * noise.inv() * R
    assert K.is_positive_definite
    print('A, noise, squared norm:', A, noise, norm2)
    return K


K = precision(G,D)
KH = precision(H,eye(4))
assert K == KH
print('16 K:', 16*K, 'det:', K.det())
S = K.inv()
ci = set()
for i,j,C in queries:
    minor = S.extract((i,)+C, (j,)+C).det()
    if not minor:
        ci.add((i,j,C))
assert len(queries) == 24 and ci == {(1,3,(0,2))} == separations(edges(G), [])
assert not separations(edges(H), [])
print(len(queries), 'queries, zeros (zero-based):', ci)


def exclude_directed(A, m):
    # Unit noises. Try linear first, then tanh of the parent sum.
    assert sum((t*a)**2 for a in A) < 1
    R = eye(4)-t*A
    if (R.T*R)[1,3]:
        return 'linear'
    assert not A[1,3] and not A[3,1] and not A[:,1].dot(A[:,3])
    x = Matrix(symbols('x1:5'))
    residual = x - t*(A*x).applyfunc(tanh)
    J = residual.jacobian(x)
    det = J.subs({x[0]: 0, x[2]: 0}).det()
    assert simplify(det - (1-t**m*(1-tanh(x[1])**2)*(1-tanh(x[3])**2))) == 0
    grid = [0, atanh(Rational(1,2))]
    values = Matrix(2,2,lambda i,j: simplify(J.subs(dict(zip(x,[0,grid[i],0,grid[j]]))).det()))
    assert all(v > 0 for v in values) and values.det() == -t**m/16
    print('cycle length', m, 'Jacobian grid determinant', values.det())
    return 'nonlinear'


counts = Counter()
total = 0
for n in range(5):
    for subset in combinations(range(len(arrows)+len(pairs)),n):
        total += 1
        directed = {arrows[k] for k in subset if k < len(arrows)}
        B = [pairs[k-len(arrows)] for k in subset if k >= len(arrows)]
        if separations(directed,B) - ci:
            continue
        A = zeros(4)
        for i,j in directed:
            A[j,i] = 1
        cycle = next(c for m in (4,3) for c in permutations(V,m)
                     if set(zip(c,c[1:]+c[:1])) <= directed)
        m = len(cycle)
        assert n == 4
        if B:
            # Leaf and triangle are separate invertible blocks; a product
            # law would give independent noises across the required edge.
            assert m == 3 and len(B) == 1 and len(set(B[0])-set(cycle)) == 1
            u, = set(V)-set(cycle)
            assert A[u,:].is_zero_matrix and A[:,u].is_zero_matrix
            counts['bidirected leaf'] += 1
        else:
            if m == 3:
                u, = set(V)-set(cycle)
                assert sum(A[:,u]) == 1
            counts[m,exclude_directed(A,m)] += 1
print(len(arrows), len(pairs), total, counts.total(), counts)
print('directed:', counts.total()-counts['bidirected leaf'], 'linear:', counts[3,'linear']+counts[4,'linear'])
assert total == 4048 and counts.total() == 54
assert counts['bidirected leaf'] == 24 and counts[3,'linear']+counts[4,'linear'] == 24
# Gaussian KL and the upper bound for any equivalent graph.
M = KH*S
assert M.det() == 1
eta = (M.trace()-4)/2  # log det M = 0
lam = symbols('lambda', positive=True)
floor = 5  # all smaller graphs excluded above
assert len(edges(G)) == floor
advantage = (floor-len(edges(H)))*lam-eta
assert eta == 0 and advantage.is_positive
print('eta(H), score advantage:', eta, advantage)
print('A.8, A.9, A.10, A.13, A.14, A.15; proof pp. 27-28')
print('OK')
