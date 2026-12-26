from itertools import combinations
import sympy as s

names = ('x', 'y', 'u', 'v', 'w')
A = s.Matrix([[1,0,0,0,0],[0,1,0,0,0],[1,0,1,0,0],
              [0,1,0,1,0],[1,1,1,1,1]])
S = A * A.T
edges = {(0,2),(1,3),(2,4),(3,4)}
clusters = ({0},{1},{2,3},{4})
quotient = {(i,j) for a,b in edges for i,c in enumerate(clusters)
            for j,d in enumerate(clusters) if a in c and b in d and i != j}
assert quotient == {(0,2),(1,2),(2,3)}
assert A.det() != 0 and all(S[:i,:i].det() > 0 for i in range(1,6))

def condcov(i,j,z):
    return s.simplify(S[i,j] - (S.extract([i],z)*S.extract(z,z).inv()*S.extract(z,[j]))[0]) if z else S[i,j]

def active(i,j,z):
    def walk(path):
        a = path[-1]
        if a == j:
            for k in range(1,len(path)-1):
                before, mid, after = path[k-1:k+2]
                collider = (before,mid) in edges and (after,mid) in edges
                if collider:
                    descendants = {mid}
                    while True:
                        new = descendants | {b for a,b in edges if a in descendants}
                        if new == descendants: break
                        descendants = new
                    if not descendants.intersection(z): return False
                elif mid in z: return False
            return True
        return any(walk(path+[b]) for b in range(5) if b not in path and ((a,b) in edges or (b,a) in edges))
    return walk([i])

count = 0
for i,j in combinations(range(5),2):
    rest = [k for k in range(5) if k not in (i,j)]
    for n in range(4):
        for z in combinations(rest,n):
            assert (condcov(i,j,list(z)) != 0) == active(i,j,set(z))
            count += 1
assert count == 80
assert condcov(0,1,[]) == 0 and condcov(0,1,[2,3]) == 0
assert S[4,4] == 5 and S[0,4] == S[1,4] == 1
assert condcov(0,1,[4]) == -s.Rational(1,5) and active(0,1,{4})
# The sole variable path visits the center twice; its collider is outside it.
path = [0,2,4,3,1]
assert all((a,b) in edges or (b,a) in edges for a,b in zip(path,path[1:]))
colliders = [b for a,b,c in zip(path,path[1:],path[2:]) if (a,b) in edges and (c,b) in edges]
assert colliders == [4] and not set(colliders) & clusters[2]
assert [next(i for i,c in enumerate(clusters) if v in c) for v in path] == [0,2,3,2,1]
print('Theorem 1; Definitions 2, 5, 6, 7, 8; Algorithm 3; pp. 4, 5, 6, 7, 9, 14, 19')
print('Var(w)=5; Cov(x,w)=Cov(y,w)=1; Cov(x,y|w)=-1/5')
print('Cov(x,y)=0; Cov(x,y|u,v)=0; 80/80')

def blocked(path, arc, Z, sep={}, con={}, true_below={}):
    """Definition 8 for one cluster path. Arcs, separation marks, connection marks and
    true descendants are given for each middle cluster k."""
    for k in path[1:-1]:
        cut = bool(sep.get(k,set()) & set(path))
        mark = bool(con.get(k,set()) & Z)
        if arc[k] == 'marginal' and (k in Z or cut): return True
        if arc[k] == 'conditional' and (cut or not (mark or ({k}|true_below.get(k,set())) & Z)): return True
        if arc[k] == 'never' and not mark: return True
    return False

assert blocked('XZY', {'Z':'never'}, {'W'})
assert not blocked('XZY', {'Z':'never'}, {'W'}, con={'Z':{'W'}})
print('X-Z-W-Z-Y; central colliders: empty; cluster d-separated: true; DAG d-separated: false')
print('X-Z-Y with a connection mark for W: open given W')

# The two DAGs of the last paragraph. E is a set of edges, C maps each cluster to its variables.
def paths(E, path, q):
    """All simple paths that extend the given one to q."""
    if path[-1] == q:
        yield path
        return
    for b in sorted({b for e in E for b in e} - set(path)):
        if (path[-1],b) in E or (b,path[-1]) in E:
            yield from paths(E, path+[b], q)

def below(E, v):
    seen = {v}
    while True:
        new = seen | {b for a,b in E if a in seen}
        if new == seen: return seen
        seen = new

def connected(E, P, Q, Z):
    """Is some path between P and Q active given Z?"""
    def is_open(l, m, r):
        return bool(below(E,m) & Z) if (l,m) in E and (r,m) in E else m not in Z
    return any(all(is_open(*t) for t in zip(p,p[1:],p[2:]))
               for a in P for b in Q for p in paths(E,[a],b))

def arcs(E, C, i, k, j):
    """Definition 2: the labels of the arc on i-k-j over all separating sets T of clusters."""
    dep = lambda T: connected(E, C[i], C[j], set().union(*(C[c] for c in T)))
    labels, rest = set(), [c for c in C if c not in (i,j)]
    for T in (set(t) for n in range(len(rest)+1) for t in combinations(rest,n)):
        if dep(T): continue
        if k not in T: labels.add('conditional' if dep(T|{k}) else 'never')
        elif dep(T-{k}): labels.add('marginal')
    return labels

def cluster_edges(E, C):
    home = {v: c for c in C for v in C[c]}
    return {(home[a],home[b]) for a,b in E if home[a] != home[b]}

E = {('x','a1'),('a1','b1'),('a2','b1'),('a2','b2'),('b2','y'),('b1','d')}
C = {'X':{'x'},'A':{'a1','a2'},'B':{'b1','b2'},'Y':{'y'},'D':{'d'}}
G = cluster_edges(E,C)
assert G == {('X','A'),('A','B'),('B','Y'),('B','D')} and list(paths(G,['X'],'Y')) == [['X','A','B','Y']]
assert arcs(E,C,'X','A','B') == arcs(E,C,'A','B','Y') == {'marginal'}
# Definition 5: the only variable path returns to A, so it is not analogous to X-A-B-Y;
# x->a1->b1 and a2->b2->y are d-connecting. Hence separation marks for Y and for X.
assert list(paths(E,['x'],'y')) == [['x','a1','b1','a2','b2','y']]
assert connected(E,{'x'},{'b1'},set()) and connected(E,{'a2'},{'y'},set())
# Algorithm 3: no conditional arc on the path and X, Y independent, hence the same marks.
assert not connected(E,{'x'},{'y'},set())
assert blocked('XABY', {'A':'marginal','B':'marginal'}, {'D'}, sep={'A':{'Y'},'B':{'X'}})
assert connected(E,{'x'},{'y'},{'d'})
print('X-A-B-Y: marginal arcs, separation marks, blocked given D; x and y d-connected given d')

E = {('a','b1'),('y','b1'),('b2','d')}
C = {'A':{'a'},'Y':{'y'},'B':{'b1','b2'},'D':{'d'}}
G = cluster_edges(E,C)
assert G == {('A','B'),('Y','B'),('B','D')} and list(paths(G,['A'],'Y')) == [['A','B','Y']]
def same_graph(F):
    """Same cluster edges and arcs; every compatible DAG passes this test."""
    return (cluster_edges(F,C) == G and 'conditional' in arcs(F,C,'A','B','Y')
            and 'never' in arcs(F,C,'A','B','D') and 'never' in arcs(F,C,'Y','B','D'))
# D is a child of B, so it is a true descendant of B.
assert not blocked('ABY', {'B':'conditional'}, {'D'}, true_below={'B':{'D'}})
between = [('a','b1'),('a','b2'),('y','b1'),('y','b2'),('b1','d'),('b2','d')]
dags = [set(t)|inner for n in range(7) for t in combinations(between,n)
        for inner in (set(),{('b1','b2')},{('b2','b1')})]
compatible = [F for F in dags if same_graph(F)]
separated = [F for F in compatible if not connected(F,{'a'},{'y'},{'d'})]
assert E in compatible and separated == compatible
print('A-B-Y: conditional arc, D true descendant of B, open given D; a and y d-separated given d in',
      len(separated), 'of', len(compatible), 'DAGs with this graph')
print('OK')
