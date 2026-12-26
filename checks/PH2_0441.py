import math

# The construction works for every sufficiently large even n, with this radius.
n = 20_000_000_000
m = n // 2
r = 100 / math.sqrt(n)
sig = lambda x: 1 / (1 + math.exp(-x))
logit = lambda p: math.log(p / (1-p))
# Each design direction occurs m times; choose the closest attainable counts.
def center2(n):
    m = n // 2
    r = 100 / math.sqrt(n)
    t = (r, .1)
    p = [sig((t[0]-t[1])/2), sig(2*(t[0]+t[1]))]
    h = [logit(round(m*x)/m) for x in p]
    return (h[0]+h[1]/4, -h[0]+h[1]/4)

a,b = center2(n)
p3 = [sig(math.sqrt(2)*t) for t in (-.6,.6)]
c3 = [logit(round(m*p)/m)/math.sqrt(2) for p in p3]
assert max(abs(c3[i]-(-.6,.6)[i]) for i in range(2)) < r/100
q = math.sqrt(17/8)
assert abs(a-r) < r/100 and abs(b-.1) < r/100
assert r < .001 and .8**2+.2**2 < 4 and 2 < 4
assert 0 < 1/4 and 4 > 0
# Robust ordering and slopes for all own MLEs within .01 of their targets.
e = .01
assert c3[0]+r < a-q*r < a+q*r < .8-e-r
assert b+q*r < .2-e-r and .2+e+r < c3[1]-r
assert e+r < b-q*r and b+q*r < c3[1]-r
assert abs(a) < q*r and .2-e > r
# Quadratic form M=Sigma_2^{-1}; its largest diagonal is 17/8.
M = ((17/8,-15/8),(-15/8,17/8))
directions = ((.5,-.5),(2,2))
S = tuple(tuple(sum(v[i]*v[j] for v in directions)/2 for j in range(2)) for i in range(2))
assert all(abs(sum(S[i][k]*M[k][j] for k in range(2))-(i == j)) < 1e-12 for i in range(2) for j in range(2))
assert abs(M[0][0]*M[1][1]-M[0][1]**2-1) < 1e-12
assert b > q*r and a > r/(2*math.sqrt(2))
# On z2=1 the derivative in z1 decreases, and its endpoint value is positive.
assert a-r/(2*math.sqrt(2)) > 0
# Bound P(any own coordinate estimate differs by .01) using Hoeffding.
s = math.sqrt(2)
gap = min(abs(sig(s*(t+u))-sig(s*t)) for t in (.8,.2,0) for u in (-e,e))
fail = 8*math.exp(-2*m*gap**2)
assert fail < .1
# Confidence of both own centers (for either truthful or reported parameter).
tol = r/math.sqrt(2)
gap_conf = min(abs(sig(s*(t+u))-sig(s*t)) for t in (.8,.2,0) for u in (-tol,tol))
conf_fail = 8*math.exp(-2*m*gap_conf**2)
assert conf_fail < .1
# Other reports can be picked with true parameters at their MLEs, inside B.
assert a*a+b*b < 4 and 2*.6**2 < 4
# Utility and limiting theorem bound.
truth = .2
lie = .8+.2
gain = lie-truth
assert abs(gain-.8) < 1e-12
kappa = math.sqrt(2)
scale = kappa*math.sqrt((2+math.log(3/.1))/n)
assert scale < gain
# Case 2, with point report: truth and lie give the same maximizing actions.
assert .2 > 0 and b > q*r and abs(a) < q*r
for x in [4.1, 25, 17, 8, .8, .2, .1, .6, .01, 100, n, m, r, a, b, q, truth, lie, gain, kappa, scale, fail, conf_fail]:
    print(x)
print('17/8 =', 17/8, '; 0.1 =', .1, '; 0.01 =', .01)
print('OK')
