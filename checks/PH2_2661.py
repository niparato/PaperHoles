from fractions import Fraction as F
from mpmath import mp

mp.dps = 80
print('Theorem 10, p. 13; Algorithm 2, pp. 8-9')
r = 6
L = 2**r + 1
d = 2**L
T = d // 2
z = mp.sqrt(2) * mp.erfinv(1 - mp.mpf(1)/(2*L))
a = int(mp.nint(L*mp.sqrt(d)*z/2))
tail = lambda x: mp.erfc(x/mp.sqrt(2))/2
assert tail((2*a-1)/(L*mp.sqrt(d))) > 1/(4*mp.mpf(L)) > tail((2*a+1)/(L*mp.sqrt(d)))
K, B, H = T-a, T+a, d//8
n = K+B+H
# Closed neighborhoods as counts by class; cross edges are complete or absent.
rows = [(K,B,0), (K,1,H), (0,B,H)]
sizes = [K,B,H]
assert min(sizes) > 1
for i, row in enumerate(rows):
    assert row[i] in (1,sizes[i])
    for j in range(3):
        assert row[j]*sizes[i] == rows[j][i]*sizes[j]
deg = list(map(sum, rows))
assert 2 <= min(deg) and T <= min(deg) <= max(deg) == d < n
covered = [max(x,y) for x,y in zip(rows[0],rows[2])]
assert covered == sizes
residual = [s-x for s,x in zip(sizes,rows[2])]
assert residual == [K,0,0]
gamma, c0, C = F(1,4), 2, 2**40
assert 0 < gamma < F(1,2) and c0 >= 1 and C*L**2*n.bit_length() < T
assert (1-gamma)*T < K < T
print('r,L,Delta,a,K,B,H,n,T,C:',r,L,d,a,K,B,H,n,T,C)

paths = {}
def build(lo, hi, prefix):
    if lo > hi:
        return
    mid = 2 if not prefix else (lo+hi)//2
    path = prefix | {mid}
    paths[mid] = path
    build(lo, mid-1, path)
    build(mid+1, hi, path)

build(1,L,set())
assert max(map(len,paths.values())) <= (L-1).bit_length()
for j in range(1,L+1):
    assert j in paths[j] and 2 in paths[1] & paths[j]
    for i in range(1,j+1):
        assert any(i <= k <= j for k in paths[i] & paths[j])

# Uniform assignment to L^2 cells. Control all three class counts.
p = F(1,L**2)
eps = F(1,8)
assert min(deg) >= K
# Dropping the sampled B vertex itself only increases its estimate.
assert K*(1-eps)*p > 1 and H*(1-eps)*p > 1
w = F(deg[1]-T,T)
gap = (H-w*K)*p
var = (w*w*K+H)*p*(1-p)
assert 0 < w < 1 and gap > 0
sd = mp.sqrt(mp.mpf(var.numerator)/var.denominator)
standard = mp.mpf(gap.numerator)/gap.denominator/sd
w_limit = F(H,T)
variance_factor = w_limit**2*F(T,d) + F(H,d)
assert variance_factor == F(5,32)
assert (1+w_limit)**2/4/variance_factor == F(5,2)
assert gap == ((1+w_limit)*a - 1 - F(a*(a-1),T))*p
bad = L*(tail(standard)+1/sd)+3*L*mp.exp(-mp.mpf(H)/L**2)
print('B variance coefficient 5/32, standardized gap',standard,'bad bound',bad)
assert min(sizes) == H
sigma = mp.sqrt(d*(L**2-1))/L**2
x = 2*a/(L**2*sigma)
qlo, qhi = tail(x)-1/sigma, tail(x)+1/sigma
pair_bound = qlo-(L-2)*qhi**2-bad
assert 0 < pair_bound < qlo < qhi < 1
target = F(1,4*L)
assert qlo < float(target) and abs(float(qhi/float(target))-1) < 0.01
assert L*target-(L*target)**2 == F(3,16)
print('q bounds',qlo,qhi,'event lower bound',pair_bound,'asymptotic coefficient 3/16')

coins = [F(2**j,d) for j in range(1,L+1)]
assert coins[-1] == 1 and all(0 < v < 1 for v in coins[:-1])
miss = mp.mpf(1)-mp.mpf(coins[0].numerator)/coins[0].denominator
first = miss**(K+B)*(1-miss**H)
last = F(1)
for v in coins[1:-1]:
    last *= 1-v
assert last > F(1,4)
expected = first*pair_bound*K*last.numerator/last.denominator
assert expected > 2*L
print('first H only, conditional last, E lower bound, benchmark:',first,float(last),expected,2*L)

# Concrete estimator allocation: balanced to within rounding in each class,
# except that in the final cell K catches up with B.
counts = [[s//L**2 for s in sizes] for j in range(L)]
counts[-1][0] = counts[-1][1]
for i,s in enumerate(sizes):
    assert sum(row[i] for row in counts) <= s
    assert all((1-eps)*s*p <= row[i] <= (1+eps)*s*p for row in counts)
eligible = []
for j,(k,b,h) in enumerate(counts):
    assert k+b and b+h and k+h
    if not j:
        continue
    assert F(deg[1]*k,k+h) < T
    eligible.append(K*int(F(d*k,k+b) >= T))
assert eligible[:-1] == [0]*(L-2) and eligible[-1] == K
print('eligible before and at last iteration:',*eligible[-2:])

# Repair: threshold (1+3k/(8L))T_i in iteration k, error max(R,T_i)/(8L), pairs in [2L]x[L], wake set S_(k+1).
err = F(1,8*L)
for k in range(1,L+1):
    t = 1+3*k*err
    assert 1+err < t <= 2*(1-err)  # R < T_i fails, R >= 2T_i passes
    assert all((2*L-i+1)*L-k+1 > L**2 for i in range(1,L+1))  # 1-M/(2L^2) < 1/2
    if k < L:
        low = (t+3*err)/(1+err)  # least R/T_i that can pass in iteration k+1
        assert low > 1 and (1-err)*low >= t  # it passes in iteration k as well
        assert all(any(k < l <= j for l in paths[k+1] & paths[j]) for j in range(k+1,L+1))
missed = sum(not any(k < l <= j for l in paths[k] & paths[j]) for k in range(1,L) for j in range(k+1,L+1))
assert missed > 0
print('repair: failed tests stay failed; S_(k+1) reaches all later estimators, S_k misses',missed,'pairs')
print('OK')
