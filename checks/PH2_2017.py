import math
from fractions import Fraction as F

# Equation (1), with exp(1/tau)=3 and unit feature vectors.
g = [(0, 1), (1, 0), (-1, 0)]
u, e = (1, 0), (-1, 0)
def posterior(x):
    scores = [sum(a*b for a, b in zip(x, y)) for y in g]
    weights = [F(3)**s for s in scores]
    return tuple(w / sum(weights) for w in weights)

P, Q = posterior(u), posterior(e)
assert all(sum(a*a for a in v) == 1 for v in g + [u, e])
assert P == (F(3,13), F(9,13), F(1,13))
assert Q == (F(3,13), F(1,13), F(9,13))
ys, yu, ye = {0}, {1,2}, {1,2}
assert not ys & yu and ys | yu == {0,1,2}
assert not ys & ye and ys | ye == {0,1,2}
m, delta = 100, F(1,4)
class_prior = {1: F(1,2), 2: F(1,2)}
prior = sum(class_prior[y] for y in ye)
assert sum(class_prior.values()) == 1 and set(class_prior) == yu
assert m > 0 and 0 < delta < 1 and 0 < prior <= 1
assert len(ye)/len(yu) == 1

def kl(p, q):
    return sum(float(a)*math.log(float(a/b)) for a,b in zip(p,q))

value = kl(P,Q)
assert abs(value - kl(Q,P)) < 1e-14
rhs = math.sqrt(math.log(float(1/prior/delta))/(2*m))
assert value > rhs
pn = tuple(p/sum(P[1:]) for p in P[1:])
qn = tuple(q/sum(Q[1:]) for q in Q[1:])
proof_kl = kl(qn,pn)
assert pn == (F(9,10), F(1,10)) and qn == (F(1,10), F(9,10))
assert proof_kl > 1
bound = math.exp(-2*m)
assert 1 > bound
print('P = (3,9,1)/13; Q = (3,1,9)/13')
print('m = 100; delta = 1/4; p(Y^e) = 1; tau = 1/log 3')
print(f'KL = (8/13) log 9 = {value:.6f}')
print(f'bound = sqrt(log 4/200) = {rhs:.6f}')
print(f'gap = {value-rhs:.6f}')
print('normalized P = (9/10,1/10); Q = (1/10,9/10)')
print(f'proof KL = (4/5) log 9 = {proof_kl:.6f}')
print(f'proof probability = 1; exp(-200) = {bound:.6e}')
print('OK')
