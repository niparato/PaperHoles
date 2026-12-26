from fractions import Fraction as Q
from itertools import product
from math import ceil, e, exp, isqrt, log, sqrt

N, d, B, L = 2, 1, 1, 1
theta = (1, 1)
K, delta = 256, Q(1, 2)
P = Q(3, 2)
box = list(product((0, 1), repeat=N))
a0, a1 = min(box), max(box)
# Intersect the demand line with each edge of the box.
F = {(x, P-x) for x in (0, 1, P, P-1) if 0 <= x <= 1 and 0 <= P-x <= 1}
assert len(F) == 2 and all(sum(a) == P for a in F) and sum(a0) != P
support = d*(d+1)//2
assert 0 < delta < 1 and K > support
rounded = ceil((K-support)*Q(1))
assert K-rounded == 1
print('K, rounded, delta:', K, rounded, delta)


def phi(i, a):
    return a[i]


def cost(i, a):
    return theta[i]*phi(i, a)


kappas = []
for i in range(N):
    j = 1-i
    assert abs(theta[i]) <= B and phi(i, a0) == 0
    assert all(abs(phi(i, a)) <= L and 0 <= cost(i, a) <= B*L for a in box)
    x = phi(i, a1)-phi(i, a0)
    assert x*x == max((phi(i, a)-phi(i, b))**2 for a in box for b in box) == 1
    prob = 1/(1+exp(cost(i, a1)-cost(i, a0)))
    assert 0 < prob < 1 and prob**K > 0
    # 1/sigma'(z) increases with |z|.
    z = B*abs(x)
    kappas.append(2+exp(z)+exp(-z))
    # For either sign of the other slope, payment is linear in that
    # slope and affine along F. Its extrema occur at these corners.
    payments = [min(b*phi(j, v) for v in F)-b*phi(j, a)
                for b in (-B, 0, B) for a in F]
    floor_cost = min(cost(i, a) for a in F)
    assert floor_cost == Q(1, 2) and max(payments) == 0
    upper = max(payments)-floor_cost
    # K equal answers: (4) minimizes K log(1+exp(-s*theta*x)), s = 1 or -1,
    # which decreases in s*theta*x, so the fitted value is an end of [-B, B].
    constant = {s: B if s*x > 0 else -B for s in (1, -1)}
    assert sorted(constant.values()) == [-B, B]
    fitted = B
    assert fitted == theta[i] == theta[j]
    other = min(fitted*phi(j, v) for v in F)
    for a in F:  # every point ties; both sides extend affinely
        own_hat, other_hat = fitted*phi(i, a), fitted*phi(j, a)
        lhs = other_hat+min(fitted*phi(i, v) for v in F)
        utility = other-other_hat-cost(i, a)
        assert lhs >= 1 > other == Q(1, 2)
        assert own_hat+other_hat == P and utility == -1 < own_hat-cost(i, a) == 0
        print('p. 15 before (15):', i, a, lhs, '>', other, 'utility', utility)

scale = max(e, 4*e*B*L*(K-1)/d)
eps = sqrt(max(kappas)*(log(1/delta)+d*log(scale))*d/(K-support))
assert upper < -eps and int(upper >= -eps) < 1-delta
assert round(eps, 4) == 0.4147 and round(-eps-upper, 4) == 0.0853
print(f'(12), p. 14: epsilon {eps:.4f}, gap {(-eps-upper):.4f}')
print('utility ceiling, success probability, required:', upper, int(upper >= -eps), 1-delta)
# Algorithm 2: integer floor of 5 K sqrt(s)/6 via integer square root.
T = 0
for s in range(1, 1025):
    M = isqrt((5*K)**2*s)//6
    assert (6*M)**2 <= (5*K)**2*s < (6*(M+1))**2
    T += K+M
    bound = 2*K*B*L*s+upper*(T-K*s)
    assert bound == -Q(1, 2)*T+Q(5, 2)*K*s
assert bound < -Q(1, 4)*T
print('p. 16: stages, T, cumulative utility ceiling:', s, T, bound)
# Repair: first term of (6) over {a in F: phi_i(a) = 0} if this set is not
# empty (demand 1), or over F with agent i priced at B*|phi_i|. Everything is
# linear along F, so its end points decide. The slopes run over an exact grid.
grid = [Q(k, 8) for k in range(-8*B, 8*B+1)]
cases = 0
for demand in (P, Q(1)):
    ends = {(y, demand-y) for y in (max(Q(0), demand-1), min(Q(1), demand))}
    for slope in product(grid, repeat=N):
        total = {a: sum(slope[i]*phi(i, a) for i in range(N)) for a in ends}
        for a in ends:
            if total[a] > min(total.values()):
                continue
            for i in range(N):
                j = 1-i
                terms = [min(slope[j]*phi(j, v)+B*abs(phi(i, v)) for v in ends)]
                terms += [slope[j]*phi(j, v) for v in ends if phi(i, v) == 0]
                assert len(terms) == (2 if demand == 1 else 1)
                for term in terms:
                    utility = term-slope[j]*phi(j, a)-cost(i, a)
                    assert term >= total[a]
                    assert utility >= slope[i]*phi(i, a)-cost(i, a)
                    cases += 1
print('repaired (6): utility >= fitted minus true cost in all', cases, 'cases')
print('OK')
