from fractions import Fraction as F
from math import exp, isclose, log, sqrt

H, d, B, Bt = 2, 4, 4, 4
p = F('0.505')
q = 1-p
delta = F(1, 2)
assert 0 < delta < 1 and B >= 1
zero = (0,)*d
e1, e2, e3, e4 = [tuple(int(i == j) for i in range(d)) for j in range(d)]
features = (((p,q,0,0), (q,p,0,0)), ((F(1,2),F(1,2),0,0),))
Amax = max(map(len, features))
assert Amax == 2 and len(features[1]) == 1

def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))

def norm2(x):
    return dot(x,x)

# Verify Lambda z = mean, hence mean^T z is the squared coefficient.
def coefficient(law, lam, z):
    assert sum(w for w,x in law) == 1 and lam > 0
    mean = tuple(sum(w*x[i] for w,x in law) for i in range(d))
    assert all(lam*z[i]+sum(w*x[i]*dot(x,z) for w,x in law) == mean[i]
               for i in range(d))
    c2 = dot(mean,z)
    assert 0 < c2 <= 1
    return c2

T = 4
lam = F(1,T)
print('Theorem 3.3 p. 4; Assumptions 2.1, 3.1; Definition 3.2; D.1 p. 20')
print('p =', float(p), 'H,d,B,B_theta,Amax,delta =',H,d,B,Bt,Amax,delta)
for n, actions in enumerate(features):
    sign = 1-2*n
    w = tuple(sign*t for t in e3)
    assert norm2(w) <= B**2 and norm2(e1) <= Bt**2
    # Endpoints suffice: the player-2 coefficients are affine in the mixture.
    for r in (p,q):
        g = (r,r,1,0) if n else (1,0,1,0)
        b = tuple(1-t for t in g)
        assert norm2(g)+norm2(b) <= B**2
        theta = tuple(sign*(x+y) for x,y in zip(e3,g))
        assert norm2(theta) <= Bt**2 and norm2(w) <= Bt**2
        for state, rows in enumerate((actions,(e3,)*len(actions),(e4,)*len(actions))):
            scores = [dot(x,e1) for x in rows]
            winners = [i for i,v in enumerate(scores) if v == max(scores)]
            assert winners == ([0] if state == 0 else list(range(len(rows))))
            for i,x in enumerate(rows):
                assert min(x) >= 0 and sum(x)==1 and norm2(x)<=1
                pg = ((p,q)[i] if not n else r) if not state else int(state==1)
                reward = sign*int(state==1)
                assert 0 <= pg <= 1 and -1 <= reward <= 1
                assert tuple(dot(x,v) for v in (zero,g,b)) == (0,pg,1-pg)
                assert dot(x,w)==reward and dot(x,theta)==reward+sign*pg
    if n == 0:
        values = [dot(x,theta) for x in actions]
    u = actions[0]
    c1 = coefficient([(1,u)],lam,tuple(v/(norm2(u)+lam) for v in u))
    c2 = coefficient([(p,e3),(q,e4)],lam,(0,0,p/(p+lam),q/(q+lam)))
    assert c1 == norm2(u)/(norm2(u)+lam) and c2 == p*p/(p+lam)+q*q/(q+lam)
    print('player',n+1,'squared coefficients',c1,c2)

plus, minus = features[0]
assert values == [p,q] and values[0] > values[1]  # unique initial best response
loss = max(values)-values[1]
diff = tuple(x-y for x,y in zip(plus,minus))
assert diff == (loss,-loss,0,0)
margin2 = Bt**2*norm2(diff)  # attained along diff
a2 = margin2/H**2
assert a2 == 2*(2*loss)**2 and 0 < a2 < F(1,4)**2
# Thus 2a < 1, and T^a < T^(1/4) < 3/2 for this T.
assert T < F(3,2)**4
eta = log(T)/H
opt = tuple(Bt*v/sqrt(norm2(diff)) for v in diff)
assert isclose(norm2(opt), Bt**2) and isclose(dot(diff,opt),sqrt(margin2))
weights = [exp(eta*dot(x,opt)) for x in (plus,minus)]
probs = [w/sum(weights) for w in weights]
err = probs[1]
assert isclose(err, 1/(1+T**sqrt(a2)))
rhs = F(2*(Amax-1),1)/(1+(Amax-1)*T)
assert err > F(1,1)/(1+F(3,2)) >= rhs and 2*err > rhs
ng = max(max(values)-dot(probs,values),0)
assert isclose(ng,loss*err) and ng > 0 and sqrt(a2)*2 < 1
assert isclose(sum(abs(x-y) for x,y in zip(probs,(1,0))),2*err)
print('loss',float(loss),'margin',sqrt(margin2),'a',sqrt(a2))
print('T',T,'eta',eta,'minimum gap',ng,'proof LHS',2*err,'RHS',rhs)

# Repair, eta = m for m trajectories. At s the best policy of the class has
# pi_E/pi = 1+exp(-m*margin); at g,b the class and the expert are both uniform.
margin = sqrt(margin2)
fits = [m*margin >= log(m) for m in range(2,1001)]
start = 2+fits.index(True)
assert all(fits[start-2:]) and start*margin > 1  # m*margin-log(m) keeps increasing
for m in (start,1000):
    w = exp(-m*margin)
    assert w <= 1/m and float(loss)*w/(1+w) < 0.01/m
print('eta = T: the class has a policy >= expert/(1+1/T) from T =',start)
print('OK')
