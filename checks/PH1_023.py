from fractions import Fraction as Q
import mpmath as mp

mp.mp.dps = 60
# The channel factor is 10^(PL/10) N0; PL = eta log10(d) + c.
eta, distance, offset, noise, length = 2, 1, 0, 1, 1
loss = eta * mp.log10(distance) + offset
factor = mp.power(10, loss / 10) * noise
assert loss == 0 and factor == 1 and length > 0

p = [mp.mpf('0.5'), mp.mpf('0.5')]
delta = mp.exp(-4) / 4
weights = []
for j in (1, 2):
    r = mp.sqrt(1 - mp.exp(-2*j))
    prior = [(1+r)/2, (1-r)/2]
    other = [(prior[k] - delta*p[k])/(1-delta) for k in range(2)]
    assert 0 < delta < 1 and all(0 < x < 1 for x in prior + other)
    assert mp.almosteq(sum(prior), 1) and mp.almosteq(sum(other), 1)
    assert all(mp.almosteq(delta*p[k] + (1-delta)*other[k], prior[k]) for k in range(2))
    kl = sum(p[k]*mp.log(p[k]/prior[k]) for k in range(2))
    assert abs(kl-j) < mp.mpf('1e-55')
    weights.append(j)

budget = Q(3)
proportional = (Q(1), Q(2))
alternative = (Q(1, 2), Q(5, 2))
def value(B, P):
    assert all(x > 0 for x in B + P)
    assert sum(B) <= budget and sum(P) <= budget
    # Both allocations have P/B=1, hence log2(1+P/B)=1 exactly.
    assert all(P[k] == B[k] for k in range(2))
    return sum(Q(weights[k])*B[k] for k in range(2)) / length

best_prop = value(proportional, proportional)
other_value = value(alternative, alternative)
assert proportional[1] == 2*proportional[0] and sum(proportional) == budget
assert other_value > best_prop
# At a proportional allocation the budgets imply a,b <= 1.
# Rate is increasing in both arguments, so the computed point bounds the family.
assert budget / sum(weights) == 1
left = [Q(weights[k])*proportional[k] / (length*proportional[k]*(1+Q(1))) for k in range(2)]
assert left[0] != left[1]
# Largest value: with m = 1/ln 2 and l = 2 - m > 0, w*log2(1+g) <= l + m*g for all g >= 0 and w = 1, 2
# (w = 2: tangent at g = 1; w = 1: log2(1+g) <= m*g). With g = P_j/B_j this bounds F by 3*l + 3*m.
m = 1 / mp.log(2)
l = 2 - m
assert l > 0 and mp.almosteq(weights[1]*mp.log(2, 2), l + m) and mp.almosteq(weights[1]*m/2, m)
largest = weights[1]*budget  # B=P=(0,3), where log2(1+1)=1
assert mp.almosteq(3*l + 3*m, 6) and largest == 6
print('largest value:', largest, 'at B=P=(0,3)')
print('KL weights:', *weights)
print('delta = e^-4/4:', mp.nstr(delta, 12))
print('proportional value:', best_prop)
print('alternative value:', other_value)
print('difference:', other_value-best_prop)
print('equation (7b) left sides:', *left)
print('OK')
