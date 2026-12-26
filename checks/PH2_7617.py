from fractions import Fraction as F
from math import factorial, log

N, P, L = 1, 2, 7
eps, delta = F(1, 10), F(1, 100)
D = 3*N*L
# One independent standard Gaussian coordinate per index, reused in pass 2.
indices = tuple(range(D))
passes = (indices,) * P
assert len(set(indices)) == D == 21 and passes[0] == passes[1]
variances = [1] * D
sigma2 = min(variances)
assert sigma2 > 0 and all(v >= sigma2 for v in variances)
threshold = ((N+2)*log(2) + 2*log(1/eps))/sigma2
assert L >= threshold
H = (1, -1)  # diagonal of Z
assert len(H) == 2**N and all(-1 <= h <= 1 for h in H)
hI = F(sum(H), 2**N)
assert hI == 0 and H[0] == 1
print('Theorem 3.2, D.6 p. 25; Corollary C.11 p. 21; D.5 p. 24')
print('D', D, '1/eps', 1/eps, 'threshold', f'{threshold:.6f}', 'eps', float(eps))

# Bracket the Gaussian cosine moments by successive Taylor sums.
scale = 10**12

def moment(k):
    t = F(-k*k, 2)
    lo = sum(t**n / factorial(n) for n in range(31+1))
    hi = lo + t**32 / factorial(32)
    m = round(lo*scale)
    assert m-1 < lo*scale < hi*scale < m+1
    return m

a, b = moment(1), moment(2)

# Each rotation entry is a signed 1, cos, sin or zero.
axes = {
    'z': [['c','-s','0'], ['s','c','0'], ['0','0','1']],
    'y': [['c','0','s'], ['0','1','0'], ['-s','0','c']],
}

def pair(u, v):
    key = ''.join(sorted([u[-1], v[-1]]))
    m = {'11': 2*scale, '1c': 2*a, 'cc': scale+b, 'ss': scale-b}.get(key, 0)
    return -m if u.startswith('-') != v.startswith('-') else m

r = range(3)

def tensor(R):
    return [[pair(R[i][j], R[k][l]) for j in r for l in r] for i in r for k in r]

def mul(A, B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]

Z, Y = map(tensor, (axes['z'], axes['y']))
M = mul(Z, mul(Y, Z))
T = M
for _ in range(1, L):
    T = mul(M, T)
z = 2
mean = F(sum(T[3*z+j][3*j+z] for j in r), (2*scale)**D)
# Each exact factor has norm <= 1. Entry errors < 1/scale give
# norm error <= 9/scale. Telescope the product, then sum three entries.
err = 3*((1+F(9, scale))**D-1)
lo, hi = mean-err, mean+err
assert lo-hI > eps
for name, offset in [('mean', 0), ('excess', hI+eps)]:
    value = f'{float(mean-offset):.6f}'
    assert max(abs(t-offset-F(value)) for t in (lo, hi)) < F(1, 2*10**6)
    print(name, value)

q = 13
assert 2**(q-1) < 3*P*L*N/delta <= 2**q
assert lo-delta > F('0.323') > eps+delta
print('q', q, 'delta', float(delta), 'approximate mean > 0.323, claimed bound', float(eps+delta))
print('OK')
