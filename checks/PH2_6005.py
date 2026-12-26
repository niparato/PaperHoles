from fractions import Fraction as F
from itertools import product
from decimal import Decimal, getcontext

getcontext().prec = 40
K, d = 2, 10
blocks = [set(range(k*d, (k+1)*d)) for k in range(K)]
n = sum(map(len, blocks))
overlap = blocks[0] & blocks[1]
assert not overlap and set.union(*blocks) == set(range(n)) and n == 20
values = range(1, d+1)
u = (1,)*d
B = L = coupling = 1
C, eta, T = F(1, 100), F(1, 250000), 10**8
assert C > 0 and eta > 0 and T > 0 and coupling > 0


def objectives(x):
    return tuple(int(z == u) for z in x)


def reward(x):
    return F(sum(objectives(x)), K)


best = (u, u)
# Representatives of all objective pairs. Distinct pairs require at least
# their Hamming distance in block indicators many changed positions.
reps = list(product([u, (2,)*d], repeat=K))
assert set(map(objectives, reps)) == set(product([0, 1], repeat=K))
assert reward(best) == max(map(reward, reps)) == 1
for x in reps:
    assert all(0 <= v <= B for v in objectives(x)) and abs(reward(x)) <= B
    for y in reps:
        changes = [abs(a-b) for a, b in zip(objectives(x), objectives(y))]
        distance_lb = sum(changes)
        assert max(changes) <= L*distance_lb
        assert max(changes) <= L*distance_lb + coupling*len(overlap)
    g = [reward((x[0], u)), reward((u, x[1]))]
    assert g == [F(1+v, 2) for v in objectives(x)]
    gaps = [reward(best)-v for v in g]
    assert min(gaps) >= 0 and sum(gaps) == reward(best)-reward(x)
    if not any(objectives(x)):
        miss = x
        assert gaps == [F(1, 2)]*K
        loss = gaps[0]

weights = [1 for _ in values]
probs = [F(w, sum(weights)) for w in weights]
assert sum(probs) == 1 and len(set(probs)) == 1
for p in probs:
    for floor in [C, 0]:
        assert eta*reward(miss)/max(p, floor) == 0
hit = probs[0]**d
fixed = probs[0]**(d-1)
assert hit == F(1, 10**10) and fixed == F(1, 10**9)
assert 0 < hit < 1 and K*T > 0
prob_lb = 1-K*T*hit  # Bernoulli
assert prob_lb == F(98, 100)
block_lb = T*prob_lb*loss
assert block_lb == 49_000_000 and K*block_lb == 98_000_000
print('Theorem E.16 p. 75; Remark E.9 p. 66; proof p. 76')
print(d, n, T, '10^8', C, eta, '10^{-10}', '10^{-9}', f'{float(prob_lb):.2f}')
print('first round, summed gains vs block gap:', d*(fixed-hit)*loss, (1-hit)*loss)
assert d*(fixed-hit)*loss < (1-hit)*loss


def check(size, bias, rounded, margin):
    coeff = size/eta + (2*size*B/eta if bias else 0)
    term = eta*T*size*B**2/(2*C**2) + L*len(overlap)*int(T**0.5)
    lower = block_lb*size/d
    assert all(x.denominator == 1 for x in (coeff, term, lower))
    rhs = int(coeff)*Decimal(d).ln()+int(term)
    gap = int(lower)-rhs
    assert round(rhs) == rounded and gap > margin >= 0
    print(f'{int(lower):,} > {int(coeff):,} log {d} + {int(term):,} = about {round(rhs):,}; gap > {margin:,}')


print('(61) and (63)')
check(d, True, 37_269_388, 11_730_611)
check(n, True, 74_538_776, 23_461_223)
check(d, False, 25_756_463, 0)
print('OK')
