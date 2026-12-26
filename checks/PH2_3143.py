from fractions import Fraction as F
from itertools import combinations, permutations
from math import ceil, comb, exp, log

n, r, k, B = 9, 2, 1, 2
products = set(range(1, n))
no_purchase = 0
N = products | {no_purchase}
w = (1, 1)
p = F(1, n**2)
beta = log(3)
assert len(N) == n and 1 <= k <= r <= len(products)
assert len(w) == k + 1 and min(w) > 0 and p > 0
assert beta >= log(3) / min(w[1:])
uniform = F(1, r + 1)

for J in products:
    center = {J}
    assert len(center) == k and no_purchase not in center
    # Definition 2.1 after relabeling J first: all other options follow J.
    costs = {}
    for top in N:
        tail = N - {top}
        I = sum(j == top for j in N - center)
        P = sum(J in tail and j in tail for j in N - center)
        Q = comb(k - len(center & {top}), 2)
        assert (I, P, Q) == ((0, 0, 0) if top == J else (1, n-2, 0))
        costs[top] = w[0]*p*Q + w[1]*(I + p*P)
    d = costs[no_purchase]
    assert costs[J] == 0 and d == 1 + F(n-2, n**2)
    assert all(costs[x] == d for x in N - center)

    # Compute coefficients of 1 and rho separately before normalization.
    for A in combinations(products, r):
        options = set(A) | {no_purchase}
        assert len(options) == r + 1
        for cost, mass in [(0, 1), (d, n-1)]:
            choice = {x: F(0) for x in options}
            for top in N:
                if costs[top] == cost:
                    for x in options:
                        choice[x] += int(top == x) if top in options else uniform
            assert sum(choice.values()) == mass
            if J not in options:
                assert all(v == mass*uniform for v in choice.values())
            else:
                for x in options - center:
                    assert choice[J] - choice[x] == (1 if cost == 0 else -1)

# Gap < 1/(r+1) iff rho > r/(n+r). Compare after clearing roots.
assert 3**d.numerator * r**d.denominator < (n+r)**d.denominator
rho = 3**(-float(d))
gap = (1-rho)/(1+(n-1)*rho)
assert gap < uniform
print('Theorem 5.1, Definition 2.1, Algorithm 2, (8) p. 26, Theorem A.4 p. 27')
print('n, r, k, p, cost, rho, gap, required gap:', n, r, k, p, d, rho, gap, uniform)

# Every fixed uniform-reply path gives a sequence of B assortments.
# Enumerate reachable unions, allowing any choices along the path.
unions = {frozenset()}
for _ in range(B):
    unions = {u.union(a) for u in unions for a in combinations(products, r)}
covered = max(map(len, unions))
assert covered == r*B
wins = max(len(u.union({guess})) for u in unions for guess in products)
bound = F(wins, len(products))
assert bound == F(r*B+1, n-1) == F(5, 8) < 1
calls = ceil(len(products)/r)
assert calls == 4 and calls > 1
print('B, success bound, log coefficient, minimum samples:', B, bound, r**2, f'{calls}m vs m')


# Repair: p*beta*w_min*(n-2k) >= 3 log n. All lists for small models, with equality in this condition.
def list_law(size, bw, bw0):
    """Probability of every top-k list. Center 1, ..., k; 0 is no purchase; bw = beta*w, bw0 = beta*w_0."""
    top_k = len(bw)
    pen = 3*log(size) / (min(bw)*(size-2*top_k))
    law = {}
    for tau in permutations(range(size), top_k):
        at = {x: i for i, x in enumerate(tau)}
        cost = bw0*pen*comb(sum(i not in at for i in range(1, top_k+1)), 2)
        for i in range(1, top_k+1):
            after = [0, *range(i+1, size)]
            I = sum(at.get(j, top_k) < at.get(i, top_k) for j in after)
            P = sum(i not in at and j not in at for j in after)
            cost += bw[i-1]*(I + pen*P)
        law[tau] = exp(-cost)
    total = sum(law.values())
    return {tau: v/total for tau, v in law.items()}


full_list, lead = 1, 1
for size, weights in [(5, (1,)), (7, (1, 1)), (8, (1, 3, 1)), (9, (2, 1, 1))]:
    law = list_law(size, [log(3)*x for x in weights], 1)
    center = frozenset(range(1, len(weights)+1))
    profile = {}
    for tau, v in law.items():
        S = center & set(tau)
        profile[S] = profile.get(S, 0) + v
    for S, v in profile.items():
        missing = len(center) - len(S)
        assert v <= profile[center] * size**(-2*missing)
    full_list = min(full_list, profile[center])
    for shown in (2, 3):
        for A in combinations(range(1, size), shown):
            choice = dict.fromkeys((0, *A), 0)
            for tau, v in law.items():
                chosen = [x for x in tau if x in choice][:1] or list(choice)
                for x in chosen:
                    choice[x] += v/len(chosen)
            best, others = choice.pop(A[0]), choice.values()
            if A[0] in center:
                lead = min(lead, best - max(others))
            else:
                assert max(others) - best < 1e-12 and best - min(others) < 1e-12

# General bound: missing center products cost at most 1/15 of the full profile, so it has probability at least 15/16.
assert all(F(m*m+1, m*m)**((m-1)//2) - 1 <= F(1, 15) for m in range(9, 200))
full_bound = 1/(1+F(1, 15))
lead_bound = 2*F(2, 3)*full_bound - 1
threshold = max(F(1, 2*(s+1)) for s in range(2, 50))
assert full_list >= full_bound == F(15, 16) and lead >= lead_bound == F(1, 4) > threshold
print('repair: full list, lead, largest threshold:', full_bound, lead_bound, threshold)
print('repair, smallest values in the small models:', full_list, lead)
print('OK')
