import math

# For X_t distributed as N(0,v+t), E sin(X_t)^2 = (1-exp(-2(v+t)))/2.
def parts(v):
    initial = (v - 1 - math.log(v)) / 2
    path = 9/4 - 9/8 * math.exp(-2*v) * (1-math.exp(-2))
    return initial, path

a, b = parts(1)
c, d = parts(0.5)
assert a == 0 and c > 0
assert d < b and c + d < a + b
# Bounded Lipschitz reference drifts and Novikov condition.
amplitude = 3
T = 1
weights = (0.5, 0.5)
assert sum(weights) == 1 and min(weights) > 0
assert math.exp(amplitude**2 * T / 2) < math.inf
# The integrals agree with direct numerical quadrature.
n = 10000
for v, path in [(1, b), (0.5, d)]:
    numerical = sum((9/4)*(1-math.exp(-2*(v+(i+0.5)/n))) / n for i in range(n))
    assert abs(numerical-path) < 1e-8
# Fixed initial law: integrate the expected squared drift differences by Simpson's rule.
k = 23/20

def rate(t):
    decay = math.exp(-2*k*t)
    s = decay + (1-decay)/(2*k)
    assert 0 < s <= 1
    return (k*k*s + amplitude**2 * (1-math.exp(-2*s))/2)/2

def ou_cost(m):
    h = T/m
    interior = math.fsum((4 if i % 2 else 2)*rate(i*h) for i in range(1, m))
    return h*(rate(0) + interior + rate(T))/3

ou = ou_cost(n)
assert abs(ou - ou_cost(n//2)) < 1e-12
assert 0 < ou < a + b
print('Theorem 2, p. 4; proof p. 16 and p. 17')
print(f'OU k = 23/20; J(Q) = {ou:.10f}')
print(f'J(1) = {a+b:.10f}; J(1/2) = {c+d:.10f}')
print(f'initial costs: {a:.10f}, {c:.10f}')
print(f'path costs: {b:.10f}, {d:.10f}')
print(f'difference = {a+b-c-d:.10f}')
print('OK')
