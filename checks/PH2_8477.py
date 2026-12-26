from fractions import Fraction as F
from decimal import Decimal as D, getcontext
from math import e, log, sqrt

getcontext().prec = 50
N, d = 1, 2
m, k = 1000, 1
q = F(1, 1000*m)
p = q*q/k
mass = (1-p-q, q, p)
t = (F(0), F(-1, 3), F(-1))
y = (1, -1, 1)
assert min(mass) > 0 and sum(mass) == 1 and p <= q*q < q
prob = mass[0]**(2*m)
floor = F(99, 100)
assert prob >= 1-2*m*(q+q*q) > floor
print('m, k, q, p:', m, k, q, p, 'event probability', float(prob), '>', float(floor))

eta = threshold = F(1, 8)
head = (F(1, 2), F(-1, 2))
# At zero both tokens and their normalized values vanish. The two
# softmax weights are equal. Backpropagate through the residual sum.
weights = [F(1, 2)]*2
assert sum(weights) == 1 and sum(head) == 0
initial = -threshold
assert 1-y[0]*initial > 0
# Jacobian of (x-mean(x))/sqrt(1+var(x)) at x=0.
J = [[int(i == j)-F(1, d) for j in range(d)] for i in range(d)]
att = tuple(sum(w*h for w in weights) for h in head)
pre = tuple(head[j]+sum(att[i]*J[i][j] for i in range(d)) for j in range(d))
zero = (F(0),)*d
# Scale derivatives multiply normalized inputs; last LN feeds a zero MLP.
grad = [(zero, pre), (zero, att), (zero, zero)]
assert len(grad) == 2*N+1 and pre == (1, -1) and att == head
print('score derivatives (scale, shift)', grad)

def g(x):
    return x/(1+x*x).sqrt()


def dec(x):
    return D(x.numerator)/D(x.denominator)


gaps = []
for count in (1, len(grad)):
    shifts = []
    for i, (scale, shift) in enumerate(grad):
        step = eta*y[0] if i < count else 0
        assert all(1+step*v == 1 for v in scale)
        a, b = (step*v for v in shift)
        assert a == -b
        shifts.append(a)
    assert shifts[2] == 0
    print('shift amplitudes:', *shifts)
    a, b, _ = map(dec, shifts)
    scores = [a+sum(dec(w)*(g(a+g(z))+b) for w, z in zip(weights, (D(0), dec(x))))-dec(threshold) for x in t]
    print('scores:', *(f'{s:.6f}' for s in scores))
    pred = tuple(1 if s > 0 else -1 for s in scores)
    assert min(map(abs, scores)) > D('0.03') and scores[0] < 1
    assert pred == ((1, -1, -1) if count == 1 else (1, 1, -1))
    errors = [int(a != b) for a, b in zip(pred, y)]
    empirical = errors[0]
    assert empirical == 0
    # A linear function on the simplex attains its maximum at a vertex.
    gaps.append(max(sum(w*r for w, r in zip(client, errors))-empirical for client in (mass, mass)))
assert gaps == [p, p+q] and gaps[0] > 0
ratio = gaps[1]/gaps[0]
B = (2*N+1)*sqrt(1+log(2*N+1)/log(2*d))
assert ratio == 1+k/q and ratio > B
print('gaps:', *gaps, 'ratio:', ratio, 'Eq. (2):', f'{B:.3f}')
# Evaluate the displayed factors in Appendix A for illustrative c=1.
L = [2*d*r*r*log(2*d*r) for r in (1, 2*N+1)]
logs = [log(e*2*m/u) for u in L]
assert logs[0] > logs[1] > 0
A9 = sqrt(L[1]*logs[1]/(L[0]*logs[0]))
assert A9 < B < ratio
print('Appendix A p. 21 (A.9):', f'{A9:.3f}')
print('OK')
