import math
from fractions import Fraction as F

pweights = (F(1, 2), F(1, 2))
qweights = (F(1, 10), F(9, 10))
a = (0, 1)
noise_transition = noise_observation = F(1)
y = 10
assert sum(pweights) == sum(qweights) == 1
assert all(w > 0 for w in pweights + qweights)
assert noise_transition > 0 and noise_observation > 0
variances = tuple(F(v*v) + noise_transition + noise_observation for v in a)
assert variances == (2, 3)

def density(v):
    return math.exp(-y*y/(2*float(v))) / math.sqrt(2*math.pi*float(v))

fs = tuple(map(density, variances))
p = sum(float(w)*f for w, f in zip(pweights, fs))
q = sum(float(w)*f for w, f in zip(qweights, fs))
k = sum(float(w)*math.log(float(w/v)) for w, v in zip(qweights, pweights))
lp, lq = math.log(p), math.log(q)
expected_log_f = -0.5*math.log(4*math.pi) - sum(float(w)*(y*y+v*v)/4 for w, v in zip(qweights, a))
assert k > 0 and lp < lq-k < lq+k
assert expected_log_f < lq
assert lp >= expected_log_f-k
for name, value in [('log p', lp), ('log q', lq), ('K', k), ('log q + K', lq+k), ('main gap', lq+k-lp), ('log q - K', lq-k), ('appendix gap', lq-k-lp), ('E log F', expected_log_f)]:
    print(f'{name}: {value:.8f}')
print('parameters: y=10, weights 1/10 9/10, Appendix C.3, equations 56 59, pages 22 23')
print('OK')
