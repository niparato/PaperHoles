from itertools import combinations, product, permutations
import sympy as s

S = range(2)
A = range(2)
groups = list(combinations(range(3), 2))
gamma = s.Rational(1, 2)
beta = 1
initial = 0
# Transition probabilities, indexed by state, joint action, next state.
def p(state, a, b, next_state):
    one = s.Rational(a + b, 2)
    return one if next_state else 1 - one

for state, a, b in product(S, A, A):
    probs = [p(state, a, b, t) for t in S]
    assert sum(probs) == 1 and all(x >= 0 for x in probs)
    assert probs == [p(state, b, a, t) for t in S]
assert len(groups) == 3 and all(sum(i in g for g in groups) == 2 for i in range(3))
assert 0 <= gamma < 1 and beta > 0 and initial in S
agents = range(3)
c = s.E / (1 + s.E)
for corrected in (False, True):
    r = {(i,x,a): (1, int(a == x), int(a != x))[i] if corrected else 0
         for i,x,a in product(agents,S,A)}
    if corrected:
        assert all(any(r[i,x,a] for x,a in product(S,A)) for i in agents)
    Z = {(i,x): sum(s.exp(beta*r[i,x,a]) for a in A) for i,x in product(agents,S)}
    pi = {k: s.exp(beta*v)/Z[k[:2]] for k,v in r.items()}
    means = (1,c,c) if corrected else (0,0,0)
    for i,x in product(agents,S):
        assert Z[i,x] == Z[i,0] and s.cancel(sum(pi[i,x,a] for a in A)) == 1
        assert sum(pi[i,x,a]*r[i,x,a] for a in A) == means[i]
    print('altruism effects:', means)
    for i,j in permutations(agents,2):
        for lam in (0,1,-1):
            V = (s.log(Z[i,0])/beta + lam*means[j])/(1-gamma)
            for x in S:
                q = []
                for a in A:
                    total = 0
                    for b in A:
                        ri, rj = r[i,x,a], r[j,x,b]
                        R = ri + lam*rj
                        if lam == -1:
                            assert 0 <= ri+x <= 2 and (ri+x)-(rj+x) == R
                        total += pi[j,x,b]*(R + gamma*sum(p(x,a,b,t)*V for t in S))
                    q.append(s.expand(total))
                    assert s.cancel(s.expand(q[a]-r[i,x,a]-lam*means[j]-gamma*V)) == 0
                    if not corrected:
                        assert V == 2*s.log(2) and q[a] == s.log(2)
                weights = [s.exp(beta*s.cancel(v-q[0])) for v in q]
                for a in A:
                    assert s.cancel(weights[a]/sum(weights)-pi[i,x,a]) == 0
                # Entropy-regularised Bellman equation, log pi = beta*r - log Z.
                assert s.cancel(s.expand(sum(pi[i,x,a]*(q[a]-r[i,x,a]+s.log(Z[i,x])/beta)
                                             for a in A)-V)) == 0
    assert {r[i,x,a]+x-r[i,x,a] for i,x,a in r} == {0,1}

    z = s.Symbol('z')
    def block(j,a,d):
        T = s.Matrix([[sum(pi[j,x,b]*p(x,a,b,t) for b in A) for t in S] for x in S])
        return s.eye(len(S))-d*T.subs(s.E,z)

    if corrected:
        print('minor unit (2c-1)/32 =', s.factor((2*c-1)/32))
    for i in agents:
        j,k = [u for u in agents if u != i]
        top = block(j,0,gamma).row_join(block(k,0,gamma))
        for d in ([1,gamma] if corrected else [1]):
            M = top.col_join(block(j,1,gamma).row_join(block(k,1,d)))
            det = s.factor(M.det(method='domain-ge')).subs(z,s.E)
            minor = s.factor(M[:3,:3].det()).subs(z,s.E)
            print(i+1, 'last discount', d, 'det', det, 'minor', minor)
            if corrected and d == 1:
                assert det.is_zero is False and M.rows == M.cols == 4
                continue
            if corrected:
                assert (M*s.Matrix([1,1,-1,-1])).applyfunc(s.cancel) == s.zeros(4,1)
            expected = (2*c-1)/32 * (-2,-1,1)[i] if corrected else -s.Rational(1,16)
            assert s.cancel(minor-expected) == 0 and minor.is_zero is False
            assert det == 0 and M.rows-1 == 2*len(S)-1 == 3
            if not corrected:
                print(M.tolist())
                restored = top.col_join(block(j,1,gamma).row_join(block(k,1,gamma)))
                assert restored.rank() == 2
                print(i+1, 'zero rewards, discount restored: rank', restored.rank())

# Egoistic partners whose expected rewards depend on the state: every altruism level of agent 1 fits the same policies.
level, v0, v1 = s.symbols('level v0 v1', real=True)
ratio = s.exp(3*s.log(3) - 4*s.log(2))
kappa = 3*s.log(3) - 4*s.log(2)
print('ratio inside the logarithm =', ratio)
r = {(1,0,0): s.Integer(0), (1,0,1): s.log(3), (1,1,0): s.log(2), (1,1,1): s.log(2)}
r.update({(2,x,a): r[1,1-x,a] for x,a in product(S,A)})
r.update({(0,x,a): level*(a-4*x)*kappa for x,a in product(S,A)})
logpi = {(i,x,a): r[i,x,a] - 2*s.log(2) if i else -s.log(2) for i,x,a in r}
pi = {key: s.exp(value) for key,value in logpi.items()}
assert all(sum(pi[i,x,a] for a in A) == 1 for i,x in product(agents,S))
means = {(j,x): s.expand(sum(pi[j,x,b]*r[j,x,b] for b in A)) for j,x in product((1,2),S)}
assert ratio > 1 and all(s.expand(means[j,1]-means[j,0]) in (kappa.expand()/4, s.expand(-kappa/4)) for j in (1,2))
print('expected partner rewards by state:', means)
for i,j in permutations(agents,2):
    lam = level if i == 0 else 0
    q = {(x,a): sum(pi[j,x,b]*(r[i,x,a] + lam*r[j,x,b] + gamma*(p(x,a,b,0)*v0 + p(x,a,b,1)*v1)) for b in A)
         for x,a in product(S,A)}
    bellman = [sum(pi[i,x,a]*(q[x,a]-logpi[i,x,a]) for a in A) - (v0,v1)[x] for x in S]
    V = s.solve(bellman, (v0,v1), dict=True)[0]
    # Softmax condition: q - log pi equals the value for both actions.
    assert all(s.expand((q[x,a] - logpi[i,x,a] - (v0,v1)[x]).subs(V)) == 0 for x,a in product(S,A))
    slope = s.expand(V[v1]-V[v0])
    assert s.expand(slope - (-4*level*kappa if i == 0 else 0)) == 0
    print('agent', i+1, 'partner', j+1, 'V(1)-V(0) =', slope)
for i in agents:
    j,k = [u for u in agents if u != i]
    M = block(j,0,gamma).row_join(block(k,0,gamma)).col_join(block(j,1,gamma).row_join(block(k,1,gamma)))
    print(i+1, 'discounted rank', M.rank(), 'minor', M[:3,:3].det())
    assert M.rank() == 2*len(S)-1 == 3

# All levels -1: a common shift f of all intrinsic rewards cancels for arbitrary rewards.
ri, rj, f = s.symbols('ri rj f')
assert s.expand((ri+f)-(rj+f)-(ri-rj)) == 0
print('OK')
