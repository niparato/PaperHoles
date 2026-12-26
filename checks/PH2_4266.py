from fractions import Fraction as Q
from math import exp, expm1, log, log1p, sqrt

print('Theorem 15 (p. 14), Algorithm 2 (p. 10), Appendix C.4 (p. 28)')
print('Repair: default tolerance (p. 11), Proposition 8 (p. 13), Theorem 13 (p. 14),',
      'Appendix C.2 (p. 25), Lemma 20 (p. 32)')
# Fixed fair signs. The only nontrivial Gram block has eigenvectors (1,+/-1).
s = 400
p, n, a = s+1, s**8, Q(1,s*s)
mu, Lf = 1-a, 1+a
sigma, C, c = 2, 16, Q(1,100)
L0, gamma, Tmin = 100, 2, 1
scale = sqrt(s*log(p)/n)
t = min(1,Q(C,16))*scale
eps = 3*t/100
b = Q(1,4*(s-1))
star = [Q(3,4)] + [b]*(s-1) + [Q(0)]
u = [1] + [Q(-2,s-1)]*(s-1) + [1]
assert sum(star)==1 and min(star[:-1])==b and sum(u)==0
assert min(x+t*h for x,h in zip(star,u))>0
assert sum(h*h for h in u)==2+Q(4,s-1)
assert a < c/s and 0 < mu < Lf <= L0 and gamma > 1
assert max(L0,L0/gamma)==L0
law = {-1: Q(1,2), 1: Q(1,2)}
assert sum(law.values())==1 and sum(x*q for x,q in law.items())==0
assert sum(x*x*q for x,q in law.items())==1 and 2*exp(-1/sigma**2)>1
penalty = log(p)*log(log(n))
assert b >= sqrt(C*sigma**2*s*penalty/(n*mu))
k1, k2 = mu/(2*max(L0,gamma*Lf)), 1-mu/Lf
assert k2 == Q(2,s*s+1) < Q(1,s) and log(s)/log(1/k2)<Tmin
assert k1==mu/200 and C*expm1(k1)/mu*sigma*scale >= C/100*scale > eps > 0
assert Q(3,100*16)<Q(1,100)  # works for every positive C
q = 1-Q(1,L0)
warm = q*(u[0]+u[-1]*star[0])
assert warm == Q(7,4)*q and max(sqrt(2),warm)/L0 < 3/100
full_coeff = q*q*(u[0]**2+u[-1]**2)/2
true_coeff = (q*warm)**2/2
assert full_coeff==q*q and true_coeff>1 and true_coeff-full_coeff>Q(2,5)
assert n*t*t > penalty
print('C cap divisor', C, 'M', L0, 'kappa divisor', 2*L0, 'q', q,
      'gap coefficient', true_coeff-full_coeff, '>', float(Q(2,5)))

# Work in units of t for errors and t^2 for excess losses, avoiding cancellation.
d = (sqrt(Lf)+sqrt(mu))/2
e = (sqrt(Lf)-sqrt(mu))/2
assert abs(d*d+e*e-1)<1e-15 and abs(2*d*e-a)<1e-15

def gram(v):
    g = v.copy()
    g[1] += float(a)*v[2]
    g[2] += float(a)*v[1]
    return g

for signs in ([1]*p, [(-1)**i for i in range(p)]):
    z = signs.copy()
    z[1], z[2] = d*z[1]+e*z[2], e*z[1]+d*z[2]
    noise = [x/(sqrt(n)*t) for x in z]
    assert sum(x*x for x in noise) <= Lf*p/n/t**2

    def excess(v):
        return sum(x*(g/2-h) for x,g,h in zip(v,gram(v),noise))

    def step(v):
        assert abs(sum(v))<1e-10
        g = [x-h for x,h in zip(gram(v),noise)]
        shift = sum(g)/len(v)
        move = [(shift-x)/L0 for x in g]
        out = [x+h for x,h in zip(v,move)]
        assert min(x+t*h for x,h in zip(star,out))>0
        length2 = sum(x*x for x in move)
        assert length2*t*t < eps**2
        assert excess(out)<=excess(v)+sum(x*h for x,h in zip(g,move))+L0*length2/2
        return out

    v = step(list(map(float,u)))
    A = t*v[-1]
    assert 0 < A < min(x+t*h for x,h in zip(star,v[:-1]))
    start = [(x+v[-1]*w)/(1-A) for x,w in zip(v[:-1],star)]
    full, true = excess(v), excess(step(start))
    assert true-full>0.4 and true>1 and (n-p)/(2*n)>0
    gap = n*log1p((true-full)*t*t/(0.5+full*t*t))-penalty
    assert gap>0 and true*t*t>sigma**2*log(p)/n
    print('scaled losses above baseline:',full,true,'SIC gap:',gap,
          'proof lower bound:',true*t*t,'scale:',sigma**2*log(p)/n)

# A square sample size keeps the entire rare-noise screening path rational.
d = 8
n = p = d*d
sigma, C, c = 2, 1, Q(1, 100)
L0, gamma, Tmin, eps = 1, 2, 2, Q(1, n*n)
star = [Q(i == 0) for i in range(p)]
s = sum(x > 0 for x in star)
b = min(x for x in star if x > 0)
assert min(star) >= 0 and sum(star) == 1 and s == b == 1
law = {-1: Q(1, 2*n), 0: 1-Q(1, n), 1: Q(1, 2*n)}
assert min(law.values()) > 0 and sum(law.values()) == 1
assert sum(x*q for x,q in law.items()) == 0
assert sum(x*x*q for x,q in law.items()) == Q(1,n)
assert 2*exp(-max(map(abs, law))**2/sigma**2) > 1
prob = (n-1)*law[1]*law[0]**(n-1)
assert prob > Q(1, 8)
# X = d I: normalized squared column norm and off-diagonal inner product
Lf = Q(d*d,n)
rho = Q(d*0,d*d)
mu = Q(1,2)
assert 0 < mu <= Lf == 1 and rho < c/s and 0 < c < 1
assert L0 > 0 and gamma > 1
k1 = mu/(2*max(L0,gamma*Lf))
k2 = 1-mu/Lf
assert k1 == Q(1,8) and k2 == Q(1,2)
penalty = log(p)*log(log(n))
assert b >= sqrt(C*sigma**2*s*penalty/(n*mu))
assert Tmin >= max(1,log(s)/log(1/k2))
assert 0 < eps <= C*expm1(k1)/mu*sqrt(s*sigma**2*log(p)/n)
print('n =', n, 'P(E) =', float(prob), 'kappa lower bound =', k1)

# The n-1 possible extra coordinates are interchangeable.
j = 1
y = [d*x + (i == j) for i,x in enumerate(star)]

def loss(w):
    return sum((d*x-t)**2 for x,t in zip(w,y))/(2*n)

def project(z, S):
    ordered = sorted((z[i] for i in S), reverse=True)
    shift = max((sum(ordered[:k])-1)/k for k in range(1,len(S)+1))
    return [max(Q(0),x-shift) if i in S else Q(0) for i,x in enumerate(z)]

S = set(range(p))
w = [Q(1,p)]*p
scores, losses = {}, {}
while S:
    mass = sum(w[i] for i in S)
    assert mass > 0
    w = [x/mass if i in S else Q(0) for i,x in enumerate(w)]
    assert min(w) >= 0 and sum(w) == 1
    M = Q(L0)
    for step in range(Tmin):
        g = [d*(d*x-t)/n for x,t in zip(w,y)]
        u = project([x-a/M for x,a in zip(w,g)], S)
        delta = [v-x for v,x in zip(u,w)]
        norm2 = sum(h*h for h in delta)
        assert loss(u) == loss(w)+sum(a*h for a,h in zip(g,delta))+M*norm2/2
        assert sum(u) == 1 and min(u) >= 0
        if j in S:
            assert u[j] == Q(1,2*d) and u[0] == 1-u[j]
        else:
            assert u == star
        w = u
        M = max(L0,M/gamma)
    assert norm2 == 0 < eps**2
    k = len(S)
    losses[k] = loss(w)
    scores[k] = n*log(losses[k])+k*penalty
    drop = min(S,key=w.__getitem__)
    assert (k > 2 and w[drop] == 0) or (k == 2 and drop == j) or (k == 1 and drop == 0)
    S.remove(drop)

true, pair = losses[1], losses[2]
assert true == Q(1,2*n) and pair == Q(1,4*n)
assert all(losses[k] == pair and scores[k] > scores[2] for k in range(3,p+1))
gap = n*log(pair/true)+penalty
assert abs(scores[2]-scores[1]-gap) < 1e-10 and gap < 0
assert min(scores,key=scores.get) == 2 != s
numerator = n*(true-pair)
assert numerator == Q(1,4)
ratio = numerator/pair
scale = sigma**2*log(p)
assert true-pair <= scale/n and ratio == n and ratio > scale
print('losses:', true, pair, 'SIC gap:', gap, 'proof term:', ratio, 'scale:', scale)
print('OK')
